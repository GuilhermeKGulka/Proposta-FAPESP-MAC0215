#!/usr/bin/env python3
"""Analise das execucoes do Algencan-CG (run-medicao.sh).

    ../.venv/bin/python analise.py resultados/<maquina>.csv [outros.csv ...] [-o prefixo]

Junta um ou mais CSVs (por exemplo GPU, CPU-CG e MA57 local, de rodadas
separadas) e gera <prefixo>_resumo.md e <prefixo>_resumo.csv, com uma linha
por problema. Sem -o, o prefixo e o do primeiro CSV.
  - CPU x GPU (quando os dois rodaram): mesmo istop, mesmas iteracoes externas
    e internas e mesmos contadores; f, csupn e nlpsupn dentro de 1e-8
    (f relativo a max(1, |f|));
  - GPU x MA57 local (modo ma57, Algencan 4.0.0 original):
    status (KKT ou nao), f e razao de tempos;
  - contra a tabela publicada (Algencan 4.0 + MA57, ../Algencan-GPU/table-nlp.txt):
    status e f. Nao se espera igualdade entre CG e MA57: o subproblema e outro.
Tamanho do problema: nnzprod = nnz(H_L) + 2 nnz(J), as entradas lidas por
produto Hessiana-vetor no CG. CSVs anteriores a 11/12 nao tem nnzj e usam
hlest (estimativa de nnz(H_L + rho J^T J), quando J^T J era montado).
O inicio do .md traz o resumo agregado (contagens, medianas por faixa).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

TOL = 1e-8
LIMITE = 1800.0
TABELA = Path(__file__).resolve().parent.parent / "Algencan-GPU" / "table-nlp.txt"
CONTADORES = ["outiter", "totiter", "fcnt", "gcnt", "ccnt", "jcnt", "hcnt"]
CAMPOS = ["n", "mp", "istop", "ierr", "f", "csupn", "nlpsupn", "t_solve", "t_init",
          "t_prep", "t_cg", "it_cg", "nnzh", "mem_dev", "hlnnzmax", "nnzprod"] + CONTADORES
MODOS = ("gpu", "cpu", "ma57")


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
            linhas.append({"problema": c[1], "tab_sc": int(c[2]), "tab_t": float(c[4]),
                           "tab_n": int(c[5]), "tab_m": int(c[6]),
                           "tab_f": real_fortran(c[7]),
                           "tab_csupn": real_fortran(c[8])})
    return pd.DataFrame(linhas).set_index("problema")


def kkt(st):
    """istop 0/1: ponto KKT; 2-4: viavel; 5/6: inviavel ou recuperacao."""
    return st in (0, 1)


def dfrel(a, b):
    return abs(a - b) / max(1.0, abs(b))


def compara(c, g):
    """Validacao CPU x GPU de um problema."""
    if c["istop"] != g["istop"]:
        return f"istop difere ({int(c['istop'])}/{int(g['istop'])})"
    df = dfrel(g["f"], c["f"])
    dc = abs(g["csupn"] - c["csupn"])
    dn = abs(g["nlpsupn"] - c["nlpsupn"])
    if not (df <= TOL and dc <= TOL and dn <= TOL):
        return f"FORA DA TOLERANCIA (df={df:.1e}, dc={dc:.1e}, dn={dn:.1e})"
    dif = [k for k in CONTADORES if c[k] != g[k]]
    if dif:
        return "ok (" + ", ".join(f"{k} {int(c[k])}/{int(g[k])}" for k in dif) + ")"
    return "ok (identicos)"


def compara_status(a, b):
    """Classe do par (a, b) de istops: ambos KKT, so a, so b, nenhum."""
    ka, kb = kkt(a), kkt(b)
    return "ambos KKT" if ka and kb else "so " + ("1o" if ka else "2o") if ka != kb else "nenhum KKT"


def linha_problema(prob, gr, tab):
    r = {"problema": prob}
    for modo in MODOS:
        gm = gr[gr["modo"] == modo]
        if gm.empty:
            continue
        x = gm.iloc[-1].copy()
        # ierr /= 0: o algencan aborta antes de definir istop (lixo);
        # -97 = H_L + rho J^T J nao cabe em hlnnzmax (evalhal)
        if x["status"] == "ok" and x["ierr"] != 0:
            x["status"] = "JtJ_nao_cabe" if x["ierr"] == -97 else f"ierr{int(x['ierr'])}"
        r[f"{modo}_status"] = x["status"]
        r[f"{modo}_t_total"] = x["t_total"]
        if x["status"] == "ok":
            for k in CAMPOS:
                r[f"{modo}_{k}"] = x[k]
            r[f"{modo}_kkt"] = kkt(int(x["istop"]))
    ok = {m: r.get(f"{m}_status") == "ok" for m in MODOS}
    pega = lambda m: {k[len(m) + 1:]: v for k, v in r.items() if k.startswith(m + "_")}
    if ok["cpu"] and ok["gpu"]:
        r["cpu_x_gpu"] = compara(pega("cpu"), pega("gpu"))
        r["speedup"] = r["cpu_t_solve"] / r["gpu_t_solve"]
    if ok["gpu"] and ok["ma57"]:
        r["gpu_x_ma57"] = compara_status(int(r["gpu_istop"]), int(r["ma57_istop"])) \
            .replace("1o", "GPU").replace("2o", "MA57")
        r["gpu_x_ma57_df"] = dfrel(r["gpu_f"], r["ma57_f"])
        r["razao_gpu_ma57"] = r["gpu_t_solve"] / r["ma57_t_solve"]
    # tamanho do problema: nnzprod (igual em todos os modos)
    for m in MODOS:
        if ok[m]:
            r["nnzprod"] = r[f"{m}_nnzprod"]
            r["n"], r["mp"] = r[f"{m}_n"], r[f"{m}_mp"]
            break
    if prob in tab.index:
        t = tab.loc[prob]
        r.update({k: t[k] for k in tab.columns})
        if ok["ma57"]:
            r["ma57_x_tab"] = ("mesmo status" if kkt(int(r["ma57_istop"])) == kkt(int(t["tab_sc"]))
                               else f"status difere (SC {int(t['tab_sc'])}/istop {int(r['ma57_istop'])})") \
                + f", df rel {dfrel(r['ma57_f'], t['tab_f']):.1e}"
        for m in ("gpu", "cpu"):
            if ok[m]:
                st = int(r[f"{m}_istop"])
                r["cg_x_tab"] = ("mesmo status" if kkt(st) == kkt(int(t["tab_sc"]))
                                 else f"status difere (SC {int(t['tab_sc'])}/istop {st})") \
                    + f", df rel {dfrel(r[f'{m}_f'], t['tab_f']):.1e}"
                break
    return r


def gmean(s):
    s = s.dropna()
    return np.exp(np.log(s).mean()) if len(s) else np.nan


def faixas(res, col_faixa, cortes, rotulos, col_val):
    """Tabela md: por faixa de col_faixa, contagem, mediana e media geometrica de col_val."""
    sub = res.dropna(subset=[col_faixa, col_val])
    cat = pd.cut(sub[col_faixa], cortes, labels=rotulos, right=False)
    out = ["| faixa | problemas | mediana | média geom. | fração < 1 |", "|---|---|---|---|---|"]
    for rot in rotulos:
        v = sub.loc[cat == rot, col_val]
        if len(v):
            out.append(f"| {rot} | {len(v)} | {v.median():.2f} | {gmean(v):.2f} | {(v < 1).mean():.0%} |")
    return out


def resumo_agregado(res):
    out = ["## Resumo agregado", ""]
    modos = [m for m in MODOS if f"{m}_status" in res]
    out += ["### Status por modo", "",
            "| modo | problemas | terminou (ierr 0) | KKT (istop 0/1) | timeout | outros | tempo total (h) |",
            "|---|---|---|---|---|---|---|"]
    for m in modos:
        st = res[f"{m}_status"].dropna()
        nkkt = int(res.get(f"{m}_kkt", pd.Series(dtype=bool)).fillna(False).astype(bool).sum())
        outros = st[~st.isin(["ok", "timeout"])].value_counts()
        out.append(f"| {m} | {len(st)} | {(st == 'ok').sum()} | {nkkt} | {(st == 'timeout').sum()} | "
                   + (", ".join(f"{k} {v}" for k, v in outros.items()) or "-")
                   + f" | {res[f'{m}_t_total'].sum() / 3600:.1f} |")
    out.append("")

    if "cpu_x_gpu" in res:
        c = res["cpu_x_gpu"].dropna()
        out += ["### CPU-CG × GPU (validação)", "",
                f"- {len(c)} problemas com os dois modos terminados.",
                f"- contadores idênticos e f, ‖c‖, ‖∇L‖ dentro de 1e-8: {(c == 'ok (identicos)').sum()}",
                f"- dentro da tolerância, contadores diferentes: {c.str.startswith('ok (').sum() - (c == 'ok (identicos)').sum()}",
                f"- fora da tolerância: {c.str.startswith('FORA').sum()}",
                f"- istop diferente: {c.str.startswith('istop').sum()}", "",
                "Speedup CPU/GPU (t_solve) por entradas lidas por produto Hv (`nnzprod`):", ""]
        out += faixas(res, "nnzprod", [0, 1e4, 1e5, 1e6, 1e7, np.inf],
                      ["< 1e4", "1e4–1e5", "1e5–1e6", "1e6–1e7", "≥ 1e7"], "speedup")
        out += ["", "Speedup CPU/GPU por tempo da CPU-CG:", ""]
        out += faixas(res, "cpu_t_solve", [0, 0.1, 1, 10, np.inf],
                      ["< 0,1 s", "0,1–1 s", "1–10 s", "≥ 10 s"], "speedup")
        out.append("")

    if "gpu_x_ma57" in res:
        a, b = res["gpu_status"], res["ma57_status"]
        c = res["gpu_x_ma57"].dropna()
        out += ["### GPU × MA57 local", "",
                f"- os dois terminaram: {len(c)} — " + ", ".join(f"{k}: {v}" for k, v in c.value_counts().items()),
                f"- só a MA57 terminou: {((b == 'ok') & (a != 'ok')).sum()}; só a GPU: {((a == 'ok') & (b != 'ok')).sum()}; "
                f"nenhum: {((a != 'ok') & (b != 'ok') & a.notna() & b.notna()).sum()}"]
        ak = res[res["gpu_x_ma57"] == "ambos KKT"]
        out.append(f"- ambos KKT com f igual (rel. 1e-6): {(ak['gpu_x_ma57_df'] <= 1e-6).sum()} de {len(ak)}")
        out += ["", "Razão de tempos GPU/MA57 (> 1: MA57 mais rápida), ambos KKT, por tempo da MA57 local:", ""]
        out += faixas(ak, "ma57_t_solve", [0, 0.1, 1, 10, np.inf],
                      ["< 0,1 s", "0,1–1 s", "1–10 s", "≥ 10 s"], "razao_gpu_ma57")
        out += ["", "A mesma razão por `nnzprod`:", ""]
        out += faixas(ak, "nnzprod", [0, 1e4, 1e5, 1e6, 1e7, np.inf],
                      ["< 1e4", "1e4–1e5", "1e5–1e6", "1e6–1e7", "≥ 1e7"], "razao_gpu_ma57")
        out.append("")

    if "ma57_x_tab" in res:
        c = res["ma57_x_tab"].dropna()
        mesmo = c.str.startswith("mesmo")
        r = (res["ma57_t_solve"] / res["tab_t"]).replace([np.inf, 0], np.nan).dropna()
        out += ["### MA57 local × tabela publicada", "",
                f"- {len(c)} problemas; mesmo status KKT: {mesmo.sum()}; status difere: {(~mesmo).sum()}",
                f"- razão de tempo local/tabela: mediana {r.median():.2f} (tabela: outra máquina, tempo de CPU)", ""]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="+", type=Path)
    ap.add_argument("-o", type=Path, help="prefixo da saida (padrao: o do primeiro CSV)")
    a = ap.parse_args()
    pref = a.o or a.csv[0].with_suffix("")
    df = pd.concat([pd.read_csv(f) for f in a.csv], ignore_index=True)
    # Fortran escreve expoente de 3 digitos sem a letra (4.1-138): coluna vira texto
    for c in df.columns[df.columns.get_loc("pname") + 1:]:
        if df[c].dtype == object:
            df[c] = df[c].map(lambda s: real_fortran(s) if isinstance(s, str) else s)
    nnzj = df["nnzj"] if "nnzj" in df else pd.Series(np.nan, index=df.index)
    hlest = df["hlest"] if "hlest" in df else pd.Series(np.nan, index=df.index)
    df["nnzprod"] = (df["nnzh"] + 2 * nnzj).where(nnzj.notna(), hlest)
    tab = le_tabela()
    res = pd.DataFrame([linha_problema(p, gr, tab) for p, gr in df.groupby("problema", sort=False)])
    res.to_csv(f"{pref}_resumo.csv", index=False)

    maqs = ", ".join(sorted(df["maquina"].unique()))
    out = [f"# Algencan-CG — {maqs}", "",
           "Tempos em segundos (tempo de parede da chamada ao algencan). MA57 local = Algencan 4.0.0 "
           f"original (Newton-KKT), nesta máquina; tabela = publicada (outra máquina, limite de 10 min de CPU). "
           f"Limite por execução aqui: {LIMITE:.0f} s.", ""]
    out += resumo_agregado(res)

    def v(k, x, fmt="{}"):
        val = x.get(k, np.nan)
        return "-" if val is None or (isinstance(val, float) and np.isnan(val)) else fmt.format(val)

    def t(m, x):
        s = x.get(f"{m}_status")
        return v(f"{m}_t_solve", x, "{:.3f}") if s == "ok" else (s if isinstance(s, str) else "-")

    out += ["## Por problema", "",
            "| Problema | n | m | nnzprod | istop GPU | outit | innit | CPU t | GPU t | speedup | CPU x GPU "
            "| MA57 istop | MA57 t | GPU/MA57 | GPU x MA57 | tab SC | tab t |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, x in res.iterrows():
        m = "gpu" if x.get("gpu_status") == "ok" else "cpu"
        out.append(f"| {x['problema']} | {v('n', x, '{:.0f}')} | {v('mp', x, '{:.0f}')} | "
                   f"{v('nnzprod', x, '{:.0f}')} | {v(m + '_istop', x, '{:.0f}')} | "
                   f"{v(m + '_outiter', x, '{:.0f}')} | {v(m + '_totiter', x, '{:.0f}')} | "
                   f"{t('cpu', x)} | {t('gpu', x)} | {v('speedup', x, '{:.2f}')} | {v('cpu_x_gpu', x)} | "
                   f"{v('ma57_istop', x, '{:.0f}')} | {t('ma57', x)} | {v('razao_gpu_ma57', x, '{:.2f}')} | "
                   f"{v('gpu_x_ma57', x)} | {v('tab_sc', x, '{:.0f}')} | {v('tab_t', x, '{:.3f}')} |")
    Path(f"{pref}_resumo.md").write_text("\n".join(out) + "\n")
    print(f"{len(res)} problemas; saida em {pref}_resumo.*")


if __name__ == "__main__":
    main()
