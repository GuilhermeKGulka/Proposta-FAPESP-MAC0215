#!/usr/bin/env python3
"""Compara os pre-condicionadores do CG (rodada run-precond.sh).

uso: python compara_precond.py [pasta]   (padrao: resultados/)
Le <pasta>/pc_{ref,semdiag,nenhum}.csv e escreve em Markdown, na saida padrao:
  - o resumo por variante e modo (KKT, sem KKT, estouros, tempo somado);
  - a razao de tempo contra a ref nos problemas em que as duas chegam a KKT;
  - uma tabela por modo (CPU, GPU) com tempo, iteracoes internas e do CG.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

VARS = ["ref", "semdiag", "nenhum"]
MODOS = ["cpu", "gpu"]


def carrega(pasta):
    ds = []
    for v in VARS:
        arq = Path(pasta) / f"pc_{v}.csv"
        if arq.exists():
            d = pd.read_csv(arq)
            d["var"] = v
            ds.append(d)
    d = pd.concat(ds, ignore_index=True)
    d["kkt"] = (d.status == "ok") & d.istop.isin([0, 1])
    return d


def celula(x):
    if x is None:
        return "–"
    if x.status == "timeout":
        return "estouro"
    if x.status != "ok":
        return x.status
    s = f"{x.t_solve:.3g} s ({int(x.totiter)}/{int(x.it_cg)})"
    return s if x.kkt else f"{s} ‡{int(x.istop)}"


def main():
    pasta = sys.argv[1] if len(sys.argv) > 1 else "resultados"
    d = carrega(pasta)
    idx = {(r.problema, r.modo, r["var"]): r for _, r in d.iterrows()}
    probs = list(dict.fromkeys(d.problema))
    # so os problemas com as 6 execucoes feitas
    probs = [p for p in probs if all((p, m, v) in idx for m in MODOS for v in VARS)]
    print(f"Problemas completos: {len(probs)}\n")

    print("| Modo | Variante | KKT | sem KKT | estouro | tempo somado nos KKT das 3 (s) |")
    print("|---|---|---|---|---|---|")
    for m in MODOS:
        todos = [p for p in probs if all(idx[(p, m, v)].kkt for v in VARS)]
        for v in VARS:
            xs = [idx[(p, m, v)] for p in probs]
            kkt = sum(x.kkt for x in xs)
            to = sum(x.status == "timeout" for x in xs)
            sem = len(xs) - kkt - to
            tt = sum(idx[(p, m, v)].t_solve for p in todos)
            print(f"| {m.upper()} | {v} | {kkt} | {sem} | {to} | {tt:.1f} ({len(todos)} problemas) |")
    print()

    print("| Modo | Variante | Problemas com KKT nas duas | mais rápida que a ref | média geométrica t/t_ref | mediana it. CG / ref |")
    print("|---|---|---|---|---|---|")
    for m in MODOS:
        for v in VARS[1:]:
            ps = [p for p in probs if idx[(p, m, "ref")].kkt and idx[(p, m, v)].kkt]
            if not ps:
                continue
            r = np.array([idx[(p, m, v)].t_solve / idx[(p, m, "ref")].t_solve for p in ps])
            rc = np.array([max(idx[(p, m, v)].it_cg, 1) / max(idx[(p, m, "ref")].it_cg, 1) for p in ps])
            print(f"| {m.upper()} | {v} | {len(ps)} | {int((r < 1).sum())} | {np.exp(np.log(r).mean()):.2f} | {np.median(rc):.2f} |")
    print()

    for m in MODOS:
        print(f"### {m.upper()}\n")
        print("Cada célula: tempo do Algencan (iterações internas/iterações do CG). "
              "‡k = terminou sem KKT com istop k. Negrito = a mais rápida entre as que chegaram a KKT.\n")
        print("| Problema | n | m+p | " + " | ".join(VARS) + " |")
        print("|---|---|---|" + "---|" * len(VARS))
        for p in probs:
            xs = [idx[(p, m, v)] for v in VARS]
            oks = [x.t_solve for x in xs if x.kkt]
            best = min(oks) if oks else None
            cels = []
            for x in xs:
                c = celula(x)
                if best is not None and x.kkt and x.t_solve == best:
                    c = f"**{c}**"
                cels.append(c)
            r0 = xs[0]
            n = int(r0.n) if r0.status == "ok" else "–"
            mp = int(r0.mp) if r0.status == "ok" else "–"
            print(f"| {p} | {n} | {mp} | " + " | ".join(cels) + " |")
        print()


if __name__ == "__main__":
    main()
