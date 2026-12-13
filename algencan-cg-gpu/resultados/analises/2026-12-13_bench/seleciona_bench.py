# Seleciona a lista do benchmark CPU x GPU (sem aceleracao, semdiag):
# problemas com nnzh >= 1e5 na rodada GPU sem aceleracao de 08/12
# (H_L + rho J^T J montado), em ordem crescente do tempo da GPU naquela rodada.
# Lista extra: os que estouraram (sem nnzh) naquela rodada.
# Uso (de algencan-cg-gpu/): python3 resultados/analises/2026-12-13_bench/seleciona_bench.py
import pandas as pd
ROD = "resultados/rodadas/2026-12-08_gpu-sem-acel/resultados.csv"
g = pd.read_csv(ROD).drop_duplicates("problema", keep="last")
sel = g[g.nnzh >= 1e5].sort_values("t_total")
ext = g[g.nnzh.isna()].sort_values("problema")
cab = "# gerada por resultados/analises/2026-12-13_bench/seleciona_bench.py a partir de\n# %s\n" % ROD
with open("lista_bench.txt", "w") as f:
    f.write(cab + "# nnzh >= 1e5, ordem crescente de t_total da GPU (%d problemas)\n" % len(sel))
    f.writelines(p + "\n" for p in sel.problema)
with open("lista_bench_extra.txt", "w") as f:
    f.write(cab + "# sem nnzh naquela rodada (estouro de 1800 s) (%d problemas)\n" % len(ext))
    f.writelines(p + "\n" for p in ext.problema)
print(len(sel), len(ext))
