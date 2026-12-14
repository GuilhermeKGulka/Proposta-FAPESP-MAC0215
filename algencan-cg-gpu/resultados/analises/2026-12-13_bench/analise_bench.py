# Analise do benchmark CPU x GPU (run-bench.sh).
#
#   python3 analise_bench.py <bench.csv> [<referencia.csv>]
#
# - Status por modo (KKT = istop 0 ou 1; sem KKT; estouro; falhou).
# - Speedup t_solve(CPU)/t_solve(GPU) nos problemas em que os dois chegam a KKT,
#   por faixa de entradas por produto H v, estimadas por 2 nnz(H_L) + 2 nnz(J)
#   (nnzh e o triangulo de H_L; o J ativo pode ser menor que nnzj: e um teto).
# - Diferencas de iteracoes internas entre CPU e GPU.
# - Com <referencia.csv> (por exemplo a rodada pc_semdiag de 11/12): confere
#   istop, outiter, totiter e f (1e-8 relativo) da CPU nos problemas comuns.
import sys
import numpy as np
import pandas as pd

def md(df, floatfmt=".3g"):
    # tabela em markdown se o tabulate existir; senao, texto simples do pandas
    try:
        return df.to_markdown(floatfmt=floatfmt)
    except ImportError:
        return df.to_string(float_format=lambda v: format(v, floatfmt))

def carrega(arq):
    d = pd.read_csv(arq).drop_duplicates(["problema", "modo"], keep="last")
    d["kkt"] = (d.status == "ok") & d.istop.isin([0, 1])
    d["sit"] = np.where(d.status != "ok", d.status,
                        np.where(d.kkt, "KKT", "sem KKT"))
    return d

b = carrega(sys.argv[1])
print("## Status por modo\n")
print(md(b.pivot_table(index="modo", columns="sit", values="problema",
                    aggfunc="count", fill_value=0)), "\n")

g = b[b.modo == "gpu"].set_index("problema")
c = b[b.modo == "cpu"].set_index("problema")
j = g.join(c, lsuffix="_g", rsuffix="_c", how="inner")
j["trab"] = 2 * j.nnzh_c.fillna(j.nnzh_g) + 2 * j.nnzj_c.fillna(j.nnzj_g)
ambos = j[j.kkt_g & j.kkt_c].copy()
ambos["sp"] = ambos.t_solve_c / ambos.t_solve_g
faixas = [0, 1e5, 3e5, 1e6, 1e7, 1e10]
ambos["faixa"] = pd.cut(ambos.trab, faixas)
gm = lambda s: float(np.exp(np.log(s).mean()))
t = ambos.groupby("faixa", observed=True).sp.agg(
    problemas="count", mediana="median", media_geom=gm,
    gpu_ganha=lambda s: int((s > 1).sum()))
print("## Speedup CPU/GPU (KKT nos dois), por entradas por produto\n")
print(md(t, ".2f"), "\n")
print("Total: %d problemas, GPU mais rapida em %d, mediana %.2f, media geom. %.2f\n"
      % (len(ambos), (ambos.sp > 1).sum(), ambos.sp.median(), gm(ambos.sp)))

print("## So um modo chega a KKT\n")
for a, o, nome in [("g", "c", "so GPU"), ("c", "g", "so CPU")]:
    s = j[j["kkt_" + a] & ~j["kkt_" + o]]
    print("- %s (%d): %s" % (nome, len(s), ", ".join(
        "%s (%s)" % (p, r["sit_" + o]) for p, r in s.iterrows())))
print()

dif = ambos[ambos.totiter_g != ambos.totiter_c]
print("## Iteracoes internas diferentes entre CPU e GPU (KKT nos dois): %d de %d\n"
      % (len(dif), len(ambos)))
print(md(dif[["trab", "totiter_c", "totiter_g", "it_cg_c", "it_cg_g", "sp"]]
      .sort_values("trab")), "\n")

print("## Tabela por problema\n")
cols = ["n_c", "mp_c", "trab", "sit_c", "t_solve_c", "sit_g", "t_solve_g", "t_init_g",
        "t_total_g"]
tab = j[cols].copy()
tab["sp"] = tab.t_solve_c / tab.t_solve_g
print(md(tab.sort_values("trab")), "\n")

if len(sys.argv) > 2:
    r = carrega(sys.argv[2])
    rc = r[r.modo == "cpu"].set_index("problema")
    com = c.join(rc, rsuffix="_r", how="inner")
    print("## Conferencia da CPU contra %s (%d problemas)\n" % (sys.argv[2], len(com)))
    for p, x in com.iterrows():
        igual = (x.istop == x.istop_r and x.outiter == x.outiter_r
                 and x.totiter == x.totiter_r
                 and abs(x.f - x.f_r) <= 1e-8 * max(1.0, abs(x.f_r)))
        print("- %s: %s (istop %s/%s, it %s/%s, %s/%s)" % (
            p, "igual" if igual else "DIFERENTE", x.istop, x.istop_r,
            x.outiter, x.outiter_r, x.totiter, x.totiter_r))
