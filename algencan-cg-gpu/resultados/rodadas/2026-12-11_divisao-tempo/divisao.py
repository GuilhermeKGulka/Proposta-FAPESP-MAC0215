# Divisao do t_solve em avaliacoes, Newton-KKT (sem avaliacoes), CG,
# preparacao da Hessiana e resto (ver ../../../CHANGELOG.md, 11/12).
#   ../.venv/bin/python divisao.py resultados.csv > divisao.txt
import sys
import pandas as pd

d = pd.read_csv(sys.argv[1])
d = d[(d.status == "ok")].copy()
for c in ["t_solve", "t_cg", "t_prep", "t_eval", "t_nkkt", "t_eval_nk", "n", "mp", "nnzh", "nnzj", "outiter", "totiter", "istop"]:
    d[c] = pd.to_numeric(d[c], errors="coerce")
d["aval"] = d.t_eval
d["nkkt"] = d.t_nkkt - d.t_eval_nk
d["cg"] = d.t_cg
d["prep"] = d.t_prep
d["resto"] = d.t_solve - d.aval - d.nkkt - d.cg - d.prep
cols = ["aval", "nkkt", "cg", "prep", "resto"]
for modo in ["gpu", "cpu"]:
    x = d[d.modo == modo].set_index("problema")
    print(f"\n== {modo} ==")
    out = x[["n", "mp", "istop", "outiter", "totiter", "t_solve"]].copy()
    for c in cols:
        out[c + "%"] = (100 * x[c] / x.t_solve).round(0)
    print(out.to_string())
    tot = x[cols].sum()
    print("soma:", "  ".join(f"{c} {100 * tot[c] / x.t_solve.sum():.0f}%" for c in cols),
          f"(t_solve total {x.t_solve.sum():.1f} s)")
