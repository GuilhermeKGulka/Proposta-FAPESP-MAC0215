#!/usr/bin/env python3
"""Analise das execucoes do Algencan-CG (run-medicao.sh).

    ../.venv/bin/python analise.py resultados/<maquina>.csv

Gera ao lado do CSV <maquina>_resumo.md e <maquina>_resumo.csv, com uma linha
por problema:
  - CPU x GPU (quando os dois rodaram): mesmo istop, mesmas iteracoes externas
    e internas e mesmos contadores; f, csupn e nlpsupn dentro de 1e-8
    (f relativo a max(1, |f|));
  - contra a tabela publicada (Algencan 4.0 + MA57, ../Algencan-GPU/table-nlp.txt):
    status (KKT encontrado ou nao) e f. Nao se espera igualdade: o subproblema
    e outro (CG no lugar da MA57) e nao ha aceleracao Newton-KKT.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TOL = 1e-8
TABELA = Path(__file__).resolve().parent.parent / "Algencan-GPU" / "table-nlp.txt"
CONTADORES = ["outiter", "totiter", "fcnt", "gcnt", "ccnt", "jcnt", "hcnt"]


def real_fortran(s):
    """1.0D+00 -> 1.0E+00; expoente de 3 digitos sai sem a letra: 1.3-184."""
    s = s.replace("D", "E")
    if "E" not in s:
        i = max(s.rfind("-"), s.rfind("+"))
        if i > 0:
            s = s[:i] + "E" + s[i:]
    return float(s)


def le_tabela():
    linhas = []
    for l in TABELA.read_text().splitlines():
        c = l.split()
        if len(c) >= 12 and c[0] == "Algencan":
            linhas.append({"problema": c[1], "ma57_sc": int(c[2]), "ma57_t": float(c[4]),
                           "ma57_n": int(c[5]), "ma57_m": int(c[6]),
                           "ma57_f": real_fortran(c[7]),
                           "ma57_csupn": real_fortran(c[8])})
    return pd.DataFrame(linhas).set_index("problema")


def kkt(st):
    """istop 0/1: ponto KKT; 2-4: viavel; 5/6: inviavel ou recuperacao."""
    return st in (0, 1)


def compara(c, g):
    """Validacao CPU x GPU de um problema."""
    if c["istop"] != g["istop"]:
        return f"istop difere ({int(c['istop'])}/{int(g['istop'])})"
    df = abs(g["f"] - c["f"]) / max(1.0, abs(c["f"]))
    dc = abs(g["csupn"] - c["csupn"])
    dn = abs(g["nlpsupn"] - c["nlpsupn"])
    if not (df <= TOL and dc <= TOL and dn <= TOL):
        return f"FORA DA TOLERANCIA (df={df:.1e}, dc={dc:.1e}, dn={dn:.1e})"
    dif = [k for k in CONTADORES if c[k] != g[k]]
    if dif:
        return "ok (" + ", ".join(f"{k} {int(c[k])}/{int(g[k])}" for k in dif) + ")"
    return "ok (identicos)"


def main():
    arq = Path(sys.argv[1])
    maq = arq.stem
    df = pd.read_csv(arq)
    tab = le_tabela()
    linhas = []
    for prob, gr in df.groupby("problema", sort=False):
        r = {"problema": prob}
        for modo in ("cpu", "gpu"):
            gm = gr[gr["modo"] == modo]
            if gm.empty:
                continue
            x = gm.iloc[-1].copy()
            # ierr /= 0: o algencan aborta antes de definir istop (lixo);
            # -97 = H_L + rho J^T J nao cabe em hlnnzmax (evalhal)
            if x["status"] == "ok" and x["ierr"] != 0:
                x["status"] = "JtJ_nao_cabe" if x["ierr"] == -97 else f"ierr{int(x['ierr'])}"
            r[f"{modo}_status"] = x["status"]
            if x["status"] == "ok":
                for k in ["n", "mp", "istop", "ierr", "f", "csupn", "nlpsupn", "t_solve",
                          "t_init", "t_prep", "t_cg", "it_cg", "nnzh", "hlnnzmax", "hlest"] + CONTADORES:
                    r[f"{modo}_{k}"] = x[k]
            else:
                r[f"{modo}_t_total"] = x["t_total"]
        if r.get("cpu_status") == "ok" and r.get("gpu_status") == "ok":
            c = {k[4:]: v for k, v in r.items() if k.startswith("cpu_")}
            g = {k[4:]: v for k, v in r.items() if k.startswith("gpu_")}
            r["cpu_x_gpu"] = compara(c, g)
            r["speedup"] = c["t_solve"] / g["t_solve"]
        if prob in tab.index:
            t = tab.loc[prob]
            r.update({k: t[k] for k in tab.columns})
            for modo in ("gpu", "cpu"):
                if r.get(f"{modo}_status") == "ok":
                    st = int(r[f"{modo}_istop"])
                    fm = r[f"{modo}_f"]
                    mesmo = kkt(st) == kkt(int(t["ma57_sc"]))
                    df_ = abs(fm - t["ma57_f"]) / max(1.0, abs(t["ma57_f"]))
                    r["x_ma57"] = (("mesmo status" if mesmo else f"status difere (SC {int(t['ma57_sc'])}/istop {st})")
                                   + f", df rel {df_:.1e}")
                    break
        linhas.append(r)
    res = pd.DataFrame(linhas)
    res.to_csv(arq.with_name(f"{maq}_resumo.csv"), index=False)

    out = [f"# Algencan-CG — {maq}", "",
           "Tempos em segundos (tempo de parede da chamada ao algencan). MA57 = tabela publicada "
           "(Algencan 4.0 com aceleracao Newton-KKT; outra maquina, limite de 10 min de CPU).", "",
           "| Problema | n | m | istop | outit | innit | CPU t | GPU t | speedup | CPU x GPU | MA57 SC | MA57 t | x MA57 |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]

    def v(k, x, fmt="{}"):
        val = x.get(k, np.nan)
        return "-" if val is None or (isinstance(val, float) and np.isnan(val)) else fmt.format(val)

    for _, x in res.iterrows():
        m = "gpu" if x.get("gpu_status") == "ok" else "cpu"
        tc = v("cpu_t_solve", x, "{:.3f}") if x.get("cpu_status") == "ok" else x.get("cpu_status", "-")
        tg = v("gpu_t_solve", x, "{:.3f}") if x.get("gpu_status") == "ok" else x.get("gpu_status", "-")
        out.append(f"| {x['problema']} | {v(m + '_n', x, '{:.0f}')} | {v(m + '_mp', x, '{:.0f}')} | "
                   f"{v(m + '_istop', x, '{:.0f}')} | {v(m + '_outiter', x, '{:.0f}')} | "
                   f"{v(m + '_totiter', x, '{:.0f}')} | {tc} | {tg} | {v('speedup', x, '{:.2f}')} | "
                   f"{v('cpu_x_gpu', x)} | {v('ma57_sc', x, '{:.0f}')} | {v('ma57_t', x, '{:.3f}')} | "
                   f"{v('x_ma57', x)} |")
    arq.with_name(f"{maq}_resumo.md").write_text("\n".join(out) + "\n")
    print(f"{len(res)} problemas; saida em {arq.with_name(maq)}_resumo.*")


if __name__ == "__main__":
    main()
