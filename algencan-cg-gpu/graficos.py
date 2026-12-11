#!/usr/bin/env python3
"""Graficos da rodada Algencan-CG (GPU, CPU-CG) x MA57 local.

    ../.venv/bin/python graficos.py resultados/amd_resumo.csv [dir_saida]

Le o <prefixo>_resumo.csv do analise.py e gera PNGs em dir_saida (padrao:
resultados/graficos/):
  - speedup_nnz.png: speedup CPU/GPU contra nnzprod (nnz(H_L) + 2 nnz(J), as
    entradas lidas por produto Hv no CG);
  - gpu_ma57_tempo.png: tempo GPU x tempo MA57 local (ambos KKT);
  - status.png: status final por modo.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Okabe-Ito (seguro para daltonismo); cor fixa por entidade
COR = {"gpu": "#0072B2", "cpu": "#E69F00", "ma57": "#009E73"}
NOME = {"gpu": "Algencan-CG GPU", "cpu": "Algencan-CG CPU", "ma57": "Algencan 4.0.0 + MA57 (local)"}
CINZA = "#666666"

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.6,
                     "lines.linewidth": 2, "figure.dpi": 130, "savefig.bbox": "tight"})


def main():
    res = pd.read_csv(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(sys.argv[1]).parent / "graficos"
    out.mkdir(parents=True, exist_ok=True)

    # speedup x nnzprod
    s = res.dropna(subset=["speedup", "nnzprod"])
    fig, ax = plt.subplots(figsize=(6.4, 4))
    ax.scatter(s["nnzprod"], s["speedup"], s=12, color=COR["gpu"], alpha=0.6, linewidths=0)
    ax.axhline(1, color=CINZA, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("entradas lidas por produto Hv: nnz(H_L) + 2 nnz(J)")
    ax.set_ylabel("speedup CPU/GPU (t_solve)")
    ax.set_title(f"Speedup da GPU sobre a CPU-CG — {len(s)} problemas", loc="left")
    ax.text(0.01, 0.97, "acima da linha: GPU mais rápida", transform=ax.transAxes,
            fontsize=8, color=CINZA, va="top")
    fig.savefig(out / "speedup_nnz.png")
    plt.close(fig)

    # GPU x MA57, ambos KKT
    a = res[res["gpu_x_ma57"] == "ambos KKT"]
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(a["ma57_t_solve"].clip(lower=1e-4), a["gpu_t_solve"], s=12, color=COR["gpu"],
               alpha=0.6, linewidths=0)
    lo, hi = 1e-4, 2e3
    ax.plot([lo, hi], [lo, hi], color=CINZA, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("tempo MA57 local (s)")
    ax.set_ylabel("tempo Algencan-CG GPU (s)")
    ax.set_title(f"GPU × MA57, ambos KKT — {len(a)} problemas", loc="left")
    ax.text(0.03, 0.97, "acima da diagonal: MA57 mais rápida", transform=ax.transAxes,
            fontsize=8, color=CINZA, va="top")
    fig.savefig(out / "gpu_ma57_tempo.png")
    plt.close(fig)

    # status por modo (barras horizontais empilhadas; tons de cinza por classe + rotulos)
    classes = [("KKT (istop 0/1)", "#4D4D4D"), ("terminou sem KKT", "#9E9E9E"),
               ("timeout 1800 s", "#D0D0D0"), ("JᵀJ não cabe", "#F0F0F0")]
    fig, ax = plt.subplots(figsize=(7, 2.4))
    for i, m in enumerate(["ma57", "gpu", "cpu"]):
        st = res[f"{m}_status"].dropna()
        k = int(res[f"{m}_kkt"].fillna(False).astype(bool).sum())
        v = [k, int((st == "ok").sum()) - k, int((st == "timeout").sum()),
             int((~st.isin(["ok", "timeout"])).sum())]
        x0 = 0
        for (rot, c), n in zip(classes, v):
            ax.barh(i, n, left=x0, color=c, edgecolor="white", linewidth=2,
                    label=rot if i == 0 else None)
            if n >= 25:
                ax.text(x0 + n / 2, i, str(n), ha="center", va="center", fontsize=8,
                        color="white" if c in ("#4D4D4D", "#9E9E9E") else "black")
            x0 += n
    ax.set_yticks(range(3), [NOME["ma57"], NOME["gpu"], NOME["cpu"] + " (563)"])
    ax.grid(False)
    ax.set_xlabel("problemas")
    ax.legend(ncol=4, loc="upper left", bbox_to_anchor=(0, 1.32), frameon=False, fontsize=8)
    fig.savefig(out / "status.png")
    plt.close(fig)
    print(f"graficos em {out}/")


if __name__ == "__main__":
    main()
