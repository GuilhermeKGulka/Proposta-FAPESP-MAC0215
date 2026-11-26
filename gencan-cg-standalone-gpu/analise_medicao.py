#!/usr/bin/env python3
"""Analise da medicao justa CPU x GPU (docs/MEDICAO.md).

    ../.venv/bin/python analise_medicao.py resultados/medicao/amd-rx9070xt.csv

Gera, ao lado do CSV:
  <maquina>_resumo.md        tabelas (media e desvio padrao, speedup, validacao,
                             execucoes que estouraram o limite, falhas)
  <maquina>_resumo.csv       uma linha por (conjunto, problema), para outras analises
  <maquina>_speedup_nnz.png  speedup contra nnz da Hessiana (com e sem t_init)
  <maquina>_tcg_nnz.png      tempo medio por iteracao do CG contra nnz (CPU e GPU)
  <maquina>_decomp.png       decomposicao de t_solve nos maiores problemas
  <maquina>_escala_C.png     conjunto C: speedup contra nnz por problema
  analogos aos graficos do CUTEst-Newton-CG-test (analyze_newton_cg.py):
  <maquina>_validacao.png       iter e it_cg, CPU x GPU
  <maquina>_escalabilidade.png  speedup total e so do CG contra nnz
  <maquina>_amdahl.png          speedup do CG x speedup total (fracao no CG)
  <maquina>_precisao.png        gpsupn CPU x GPU e diferenca relativa em f
  <maquina>_overhead.png        t_init e preparehv em % do t_solve da GPU

Usa uma execucao por (problema, modo): a primeira repeticao (rep 1) ou, se ela
nao existe, o rep 0 (aquecimento dos dados coletados antes de 26/11/2026, que
ficou dentro da variacao das repeticoes). O eixo de desempenho e o nnz da
Hessiana cheia (diagonal + duas metades), nao o n (ajuste de 26/11/2026).
Validacao (tolerancia 1e-8): istop = 0 nos dois modos, |f_gpu - f_cpu| <=
1e-8 max(1, |f_cpu|), gpsupn <= 1e-8 nos dois, mesmo iter.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

TOL = 1e-8
LIMITE = 3600.0

# paleta de referencia (skill dataviz, modo claro); 3 primeiros validos em todos os pares
COR = {"A": "#257de0", "B": "#f47230", "C": "#00b894"}
MARCA = {"A": "o", "B": "s", "C": "^"}
COR_MODO = {"cpu": "#257de0", "gpu": "#f47230"}
COR_DEC = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TXT = "#191919"
TXT2 = "#666666"
GRADE = "#e6e6e6"

NOME_CONJ = {"A": "A: sem caixa, nnz >= 1e5", "B": "B: com caixa, n >= 1e4",
             "C": "C: escalonados"}


def estilo(ax):
    ax.grid(True, which="major", color=GRADE, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TXT2)
    ax.tick_params(colors=TXT2, labelcolor=TXT)


def media_dp(s):
    s = s.dropna()
    if len(s) == 0:
        return np.nan, np.nan
    return s.mean(), (s.std(ddof=1) if len(s) > 1 else 0.0)


def resume(df):
    """Uma linha por (conjunto, problema)."""
    linhas = []
    for (conj, prob), g in df.groupby(["conjunto", "problema"], sort=False):
        r = {"conjunto": conj, "problema": prob}
        if (g["status"] == "falhou_compilar").any():
            r["situacao"] = "falhou compilar"
            linhas.append(r)
            continue
        for modo in ("cpu", "gpu"):
            gm = g[g["modo"] == modo]
            reps = gm[gm["rep"] == 1] if (gm["rep"] == 1).any() else gm[gm["rep"] == 0]
            ok = reps[reps["status"] == "ok"]
            r[f"{modo}_status"] = ",".join(sorted(set(gm["status"])))
            r[f"{modo}_timeout"] = bool((gm["status"] == "timeout").any())
            r[f"{modo}_reps"] = len(ok)
            for c in ("t_solve", "t_init", "t_prep", "t_cg", "t_total"):
                r[f"{modo}_{c}"], r[f"{modo}_{c}_dp"] = media_dp(ok[c])
            base = ok if len(ok) else gm[gm["status"] == "ok"]
            if len(base):
                b = base.iloc[0]
                for c in ("n", "nbds", "istop", "f", "gpsupn", "iter", "fcnt", "gcnt", "hcnt",
                          "it_cg", "nnzh", "nnzface", "mem_alloc", "mem_dev"):
                    r[f"{modo}_{c}"] = b[c]
            if modo == "gpu" and r.get("gpu_timeout") and not len(ok):
                r["gpu_t_parcial"] = gm["t_total"].max()
            if modo == "cpu" and r.get("cpu_timeout") and not len(ok):
                r["cpu_t_parcial"] = gm["t_total"].max()
        r["n"] = r.get("cpu_n", r.get("gpu_n", np.nan))
        r["nnz"] = r.get("cpu_nnzh", r.get("gpu_nnzh", np.nan))
        # speedups
        tc, tg = r.get("cpu_t_solve", np.nan), r.get("gpu_t_solve", np.nan)
        r["speedup"] = tc / tg if tg and not np.isnan(tg) else np.nan
        ti = r.get("gpu_t_init", 0.0) or 0.0
        r["speedup_sem_init"] = tc / (tg - ti) if tg and not np.isnan(tg) else np.nan
        r["speedup_cg"] = (r.get("cpu_t_cg", np.nan) / r["gpu_t_cg"]
                           if r.get("gpu_t_cg") else np.nan)
        if r.get("cpu_timeout") and not np.isnan(tg):
            r["speedup"] = np.nan
            r["speedup_sem_init"] = np.nan
            r["speedup_min"] = LIMITE / tg          # limite inferior
            r["speedup_sem_init_min"] = LIMITE / (tg - ti)
        # tempo por iteracao do CG
        for modo in ("cpu", "gpu"):
            it = r.get(f"{modo}_it_cg", np.nan)
            r[f"{modo}_tcg_it"] = r.get(f"{modo}_t_cg", np.nan) / it if it else np.nan
        r["situacao"] = valida(r)
        linhas.append(r)
    return pd.DataFrame(linhas)


def valida(r):
    if r.get("cpu_timeout") or r.get("gpu_timeout"):
        quem = [m.upper() for m in ("cpu", "gpu") if r.get(f"{m}_timeout")]
        return "estourou o limite (" + ", ".join(quem) + ")"
    if "cpu_istop" not in r or "gpu_istop" not in r:
        return "falhou"
    if r["cpu_istop"] != 0 or r["gpu_istop"] != 0:
        return f"nao convergiu (istop {int(r['cpu_istop'])}/{int(r['gpu_istop'])})"
    df_ok = abs(r["gpu_f"] - r["cpu_f"]) <= TOL * max(1.0, abs(r["cpu_f"]))
    g_ok = r["cpu_gpsupn"] <= TOL and r["gpu_gpsupn"] <= TOL
    if not (df_ok and g_ok):
        return "FORA DA TOLERANCIA"
    if r["cpu_iter"] != r["gpu_iter"]:
        return f"ok (iter {int(r['cpu_iter'])}/{int(r['gpu_iter'])})"
    return "ok"


def fmt(v, d=3):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "-"
    return f"{v:.{d}f}"


def fmt_md(m, s, d=3):
    if np.isnan(m):
        return "-"
    if not s or np.isnan(s):
        return f"{m:.{d}f}"
    return f"{m:.{d}f} ± {s:.{d}f}"


def tabela_md(res, maq, amb):
    out = [f"# Medição justa CPU × GPU — {maq}", ""]
    if amb:
        out += ["```", amb.strip(), "```", ""]
    out += ["Tempos em segundos (tempo de parede), uma execução por modo (a primeira "
            "repetição; sem aquecimento, ver MEDICAO §5). `nnz` = não nulos da Hessiana cheia. "
            "Speedup = `t_solve` CPU / GPU; \"sem init\" desconta a criação do contexto da GPU. "
            "Validação com tolerância 1e-8.", ""]
    for conj in ("A", "B", "C"):
        r = res[res["conjunto"] == conj].sort_values("nnz")
        if r.empty:
            continue
        out += [f"## {NOME_CONJ[conj]}", "",
                "| Problema | n | nnz | CPU t_solve | GPU t_solve | speedup | sem init | "
                "t_cg/it CPU (ms) | t_cg/it GPU (ms) | reps | situação |",
                "|---|---|---|---|---|---|---|---|---|---|---|"]
        for _, x in r.iterrows():
            if x.get("situacao") == "falhou compilar":
                out.append(f"| {x['problema']} | - | - | - | - | - | - | - | - | - | falhou compilar |")
                continue
            cpu = fmt_md(x.get("cpu_t_solve", np.nan), x.get("cpu_t_solve_dp", 0))
            gpu = fmt_md(x.get("gpu_t_solve", np.nan), x.get("gpu_t_solve_dp", 0))
            if x.get("cpu_timeout"):
                cpu = "> 3600 (limite)"
            if x.get("gpu_timeout"):
                gpu = "> 3600 (limite)"
            sp = fmt(x.get("speedup"), 2)
            if not np.isnan(x.get("speedup_min", np.nan)):
                sp = f"> {x['speedup_min']:.2f}"
            out.append(
                f"| {x['problema']} | {int(x['n']) if not np.isnan(x['n']) else '-'} | "
                f"{int(x['nnz']) if not np.isnan(x['nnz']) else '-'} | {cpu} | {gpu} | {sp} | "
                f"{fmt(x.get('speedup_sem_init'), 2)} | {fmt(1e3 * x.get('cpu_tcg_it', np.nan), 4)} | "
                f"{fmt(1e3 * x.get('gpu_tcg_it', np.nan), 4)} | "
                f"{int(x.get('cpu_reps', 0))}/{int(x.get('gpu_reps', 0))} | {x['situacao']} |")
        out.append("")
    # execucoes que estouraram o limite (pedido do usuario)
    to = res[res.get("cpu_timeout", False).fillna(False) | res.get("gpu_timeout", False).fillna(False)] \
        if "cpu_timeout" in res else res.iloc[0:0]
    out += ["## Execuções que estouraram o limite de 1 h", ""]
    if to.empty:
        out += ["Nenhuma.", ""]
    else:
        out += ["| Conjunto | Problema | nnz | CPU | GPU |", "|---|---|---|---|---|"]
        for _, x in to.iterrows():
            c = "> 3600 s" if x.get("cpu_timeout") else fmt(x.get("cpu_t_solve"), 1) + " s"
            g = "> 3600 s" if x.get("gpu_timeout") else fmt(x.get("gpu_t_solve"), 1) + " s"
            nnz = int(x["nnz"]) if not np.isnan(x.get("nnz", np.nan)) else "-"
            out.append(f"| {x['conjunto']} | {x['problema']} | {nnz} | {c} | {g} |")
        out.append("")
    # decomposicao da GPU
    out += ["## Decomposição do tempo da GPU", "",
            "`t_prep` líquido = `t_prep − t_init`; resto = avaliações do CUTEst, `comphpre`, busca linear.",
            "",
            "| Conjunto | Problema | nnz | t_init | t_prep líquido | t_cg | resto | mem. alocada (MB) |",
            "|---|---|---|---|---|---|---|---|"]
    for _, x in res.sort_values(["conjunto", "nnz"]).iterrows():
        if np.isnan(x.get("gpu_t_solve", np.nan)):
            continue
        ti, tp, tc, ts = x["gpu_t_init"], x["gpu_t_prep"], x["gpu_t_cg"], x["gpu_t_solve"]
        mem = x.get("gpu_mem_alloc", np.nan)
        out.append(f"| {x['conjunto']} | {x['problema']} | {int(x['nnz'])} | {fmt(ti)} | "
                   f"{fmt(tp - ti)} | {fmt(tc)} | {fmt(ts - tp - tc)} | {fmt(mem / 2**20, 1)} |")
    out.append("")
    return "\n".join(out)


def seta_limite(ax, res, col):
    """CPU estourou o limite: o speedup e so um limite inferior (marcador + seta)."""
    if col not in res:
        return
    for _, x in res[res[col].notna()].iterrows():
        conj = x["conjunto"]
        ax.scatter([x["nnz"]], [x[col]], s=42, marker=MARCA[conj], facecolors="white",
                   edgecolors=COR[conj], linewidths=1.5, zorder=4)
        ax.annotate("", xy=(x["nnz"], x[col] * 1.8), xytext=(x["nnz"], x[col] * 1.08),
                    arrowprops=dict(arrowstyle="->", color=COR[conj], lw=1.5), zorder=4)
        ax.annotate(f"> {x[col]:.1f}\n{x['problema']}\n(CPU > 1 h)", (x["nnz"], x[col]),
                    xytext=(8, -4), textcoords="offset points", fontsize=7, color=TXT,
                    va="top")


def rotula(ax, r, xcol, ycol, nomes):
    for _, x in r[r["problema"].isin(nomes)].iterrows():
        ax.annotate(x["problema"], (x[xcol], x[ycol]), xytext=(6, -2),
                    textcoords="offset points", fontsize=7, color=TXT)


def dispersao_conj(ax, r, xcol, ycol, legenda=True):
    for conj in ("A", "B", "C"):
        g = r[r["conjunto"] == conj]
        if g.empty:
            continue
        ax.scatter(g[xcol], g[ycol], s=42, marker=MARCA[conj], color=COR[conj],
                   edgecolors="white", linewidths=1.0, zorder=3,
                   label=NOME_CONJ[conj] if legenda else None)


def grafico_validacao(res, arq):
    """Analogo ao plot1 do CUTEst-Newton-CG-test: a GPU segue a mesma trajetoria?"""
    r = res[res["cpu_iter"].notna() & res["gpu_iter"].notna()].copy()
    if r.empty:
        return
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, col, tit, lg in ((axs[0], "iter", "iterações do Gencan", False),
                             (axs[1], "it_cg", "iterações de CG (total)", True)):
        dispersao_conj(ax, r, f"cpu_{col}", f"gpu_{col}")
        v = r[[f"cpu_{col}", f"gpu_{col}"]].values
        lo, hi = max(0.8, np.nanmin(v) / 1.5), np.nanmax(v) * 1.5
        ax.plot([lo, hi], [lo, hi], color=TXT2, linestyle="--", linewidth=1, zorder=2,
                label="y = x")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xlabel("CPU", color=TXT)
        ax.set_ylabel("GPU", color=TXT)
        ax.set_title(tit, color=TXT, fontsize=10)
        # rotula so quem saiu da diagonal (diferenca > 2%)
        fora = r[(r[f"cpu_{col}"] - r[f"gpu_{col}"]).abs() > 0.02 * r[f"cpu_{col}"]]
        rotula(ax, r, f"cpu_{col}", f"gpu_{col}", set(fora["problema"]))
        estilo(ax)
        if lg:
            ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("Validação: a GPU segue a trajetória da CPU (rótulo = fora da diagonal)",
                 color=TXT, fontsize=11)
    fig.tight_layout()
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def grafico_escalabilidade(res, arq):
    """Analogo ao plot2: speedup total e speedup so do CG contra o nnz."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for col, nome, mk, cor in (("speedup", "total (t_solve)", "o", COR_MODO["cpu"]),
                               ("speedup_cg", "só o CG (t_cg)", "^", COR_MODO["gpu"])):
        r = res[res[col].notna()]
        ax.scatter(r["nnz"], r[col], s=42, marker=mk, color=cor, edgecolors="white",
                   linewidths=1.0, label=f"speedup {nome}", zorder=3)
    for _, x in res[res["speedup_min"].notna()].iterrows() if "speedup_min" in res else []:
        ax.scatter([x["nnz"]], [x["speedup_min"]], s=42, marker="o", facecolors="white",
                   edgecolors=COR_MODO["cpu"], linewidths=1.5, zorder=4)
        ax.annotate("", xy=(x["nnz"], x["speedup_min"] * 1.8),
                    xytext=(x["nnz"], x["speedup_min"] * 1.08),
                    arrowprops=dict(arrowstyle="->", color=COR_MODO["cpu"], lw=1.5))
        ax.annotate(f"> {x['speedup_min']:.1f} {x['problema']} (CPU > 1 h)",
                    (x["nnz"], x["speedup_min"]), xytext=(8, -4), textcoords="offset points",
                    fontsize=7, color=TXT, va="top")
    ax.axhline(1.0, color=TXT2, linewidth=1, linestyle="--", zorder=2)
    ax.axvline(1e5, color=TXT2, linewidth=1, linestyle=":", zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.annotate("nnz = 1e5", (1e5, ax.get_ylim()[0]), xytext=(4, 6), textcoords="offset points",
                fontsize=8, color=TXT2)
    ax.set_xlabel("nnz da Hessiana", color=TXT)
    ax.set_ylabel("speedup  CPU / GPU", color=TXT)
    ax.set_title("Escalabilidade: ganho da GPU contra o nnz da Hessiana", color=TXT, fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    estilo(ax)
    fig.tight_layout()
    fig.savefig(arq, dpi=150, bbox_inches="tight")
    plt.close(fig)


def grafico_amdahl(res, arq):
    """Analogo ao plot3: o que nao e CG (CUTEst, comphpre, busca linear) limita o ganho."""
    r = res[res["speedup"].notna() & res["speedup_cg"].notna()].copy()
    if r.empty:
        return
    r["frac_cg"] = r["cpu_t_cg"] / r["cpu_t_solve"]
    fig, ax = plt.subplots(figsize=(7.5, 5.6))
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("azul", ["#cfe3fa", "#0b3d78"])
    sc = ax.scatter(r["speedup_cg"], r["speedup"], c=r["frac_cg"], cmap=cmap, vmin=0, vmax=1,
                    s=50, edgecolors=TXT2, linewidths=0.6, zorder=3)
    v = r[["speedup_cg", "speedup"]].values
    lo, hi = np.nanmin(v) / 2, np.nanmax(v) * 6       # folga a direita para os rotulos
    ax.plot([lo, hi], [lo, hi], color=TXT2, linestyle="--", linewidth=1, zorder=2,
            label="y = x (todo o tempo no CG)")
    ax.axhline(1, color=GRADE, linewidth=1, zorder=1)
    ax.axvline(1, color=GRADE, linewidth=1, zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("speedup só do CG", color=TXT)
    ax.set_ylabel("speedup total (t_solve)", color=TXT)
    ax.set_title("Lei de Amdahl: a parte serial limita o ganho total", color=TXT, fontsize=11)
    destaque = r[r["speedup_cg"] >= 5]
    rotula(ax, r, "speedup_cg", "speedup", set(destaque["problema"]))
    cb = fig.colorbar(sc, ax=ax)
    cb.set_label("fração do t_solve da CPU gasta no CG", color=TXT)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    estilo(ax)
    fig.tight_layout()
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def grafico_precisao(res, arq):
    """Analogo ao plot4: gpsupn final CPU x GPU e diferenca relativa em f."""
    r = res[(res["cpu_istop"] == 0) & (res["gpu_istop"] == 0)].copy()
    if r.empty:
        return
    piso = 1e-18                      # zeros exatos vao para o piso (escala log)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
    ax = axs[0]
    r["gc"] = r["cpu_gpsupn"].clip(lower=piso)
    r["gg"] = r["gpu_gpsupn"].clip(lower=piso)
    dispersao_conj(ax, r, "gc", "gg")
    ax.plot([piso, 1e-6], [piso, 1e-6], color=TXT2, linestyle="--", linewidth=1, zorder=2,
            label="y = x")
    ax.axhline(TOL, color=COR_DEC[3], linestyle=":", linewidth=1.2, label="tolerância 1e-8")
    ax.axvline(TOL, color=COR_DEC[3], linestyle=":", linewidth=1.2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(piso / 3, 1e-6)
    ax.set_ylim(piso / 3, 1e-6)
    ax.set_aspect("equal")
    ax.set_xlabel("gpsupn final, CPU", color=TXT)
    ax.set_ylabel("gpsupn final, GPU", color=TXT)
    ax.set_title("norma do gradiente projetado", color=TXT, fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    estilo(ax)

    ax = axs[1]
    rel = (r["gpu_f"] - r["cpu_f"]).abs() / np.maximum(1.0, r["cpu_f"].abs())
    zeros = int((rel == 0).sum())
    lv = np.log10(rel[rel > 0])
    if len(lv):
        ax.hist(lv, bins=np.arange(np.floor(lv.min()), max(-7, np.ceil(lv.max())) + 0.5, 0.5),
                color=COR_MODO["cpu"], edgecolor="white", linewidth=1.5, zorder=3)
    ax.axvline(np.log10(TOL), color=COR_DEC[3], linestyle=":", linewidth=1.2,
               label="tolerância 1e-8")
    for i, (p, v) in enumerate(zip(r.loc[rel > TOL, "problema"], rel[rel > TOL])):
        ax.annotate(p, (np.log10(v), 1), xytext=(0, 6 + 10 * i), textcoords="offset points",
                    fontsize=7, color=TXT, ha="center")
    ax.set_xlabel("log10 |f_gpu − f_cpu| / max(1, |f_cpu|)", color=TXT)
    ax.set_ylabel("problemas", color=TXT)
    ax.set_title(f"diferença no f final ({zeros} problema(s) com f idêntico, fora do gráfico)",
                 color=TXT, fontsize=10)
    ax.yaxis.get_major_locator().set_params(integer=True)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    estilo(ax)
    fig.suptitle(f"Validação: precisão preservada ({len(r)} problemas que convergiram nos dois modos)",
                 color=TXT, fontsize=11)
    fig.tight_layout()
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def grafico_overhead(res, arq):
    """Analogo ao plot5: custo de preparar a GPU, em % do t_solve da GPU, contra o nnz."""
    r = res[res["gpu_t_solve"].notna()].copy()
    if r.empty:
        return
    r["p_init"] = 100 * r["gpu_t_init"] / r["gpu_t_solve"]
    r["p_prep"] = 100 * (r["gpu_t_prep"] - r["gpu_t_init"]) / r["gpu_t_solve"]
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for col, nome, mk, cor in (("p_init", "criação do contexto (t_init)", "o", COR_DEC[0]),
                               ("p_prep", "preparehv: montagem e cópia da Hessiana da face",
                                "s", COR_DEC[1])):
        g = r[r[col] > 0]
        ax.scatter(g["nnz"], g[col], s=42, marker=mk, color=cor, edgecolors="white",
                   linewidths=1.0, label=nome, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("nnz da Hessiana", color=TXT)
    ax.set_ylabel("% do t_solve da GPU", color=TXT)
    ax.set_title("Overhead da GPU fora do CG", color=TXT, fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    estilo(ax)
    fig.tight_layout()
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def grafico_speedup(res, arq):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, col, tit in zip(axs, ("speedup", "speedup_sem_init"),
                            ("com a criação do contexto (t_solve)", "sem a criação do contexto")):
        for conj in ("A", "B", "C"):
            r = res[(res["conjunto"] == conj) & res[col].notna()]
            if r.empty:
                continue
            ax.scatter(r["nnz"], r[col], s=42, marker=MARCA[conj], color=COR[conj],
                       edgecolors="white", linewidths=1.0, label=NOME_CONJ[conj], zorder=3)
        seta_limite(ax, res, col + "_min")
        ax.axhline(1.0, color=TXT2, linewidth=1, linestyle="--", zorder=2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("nnz da Hessiana", color=TXT)
        ax.set_title(tit, color=TXT, fontsize=10)
        estilo(ax)
    axs[0].set_ylabel("speedup  T_CPU / T_GPU", color=TXT)
    axs[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("Speedup da GPU contra o nnz da Hessiana (abaixo da linha tracejada, a CPU é mais rápida)",
                 color=TXT, fontsize=11)
    fig.tight_layout()
    fig.savefig(arq, dpi=150, bbox_inches="tight")
    plt.close(fig)


def grafico_tcg(res, arq):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for modo, nome in (("cpu", "CPU (1 núcleo)"), ("gpu", "GPU")):
        r = res[res[f"{modo}_tcg_it"].notna() & (res[f"{modo}_tcg_it"] > 0)]
        ax.scatter(r["nnz"], 1e3 * r[f"{modo}_tcg_it"], s=36, color=COR_MODO[modo],
                   marker="o" if modo == "cpu" else "s", edgecolors="white", linewidths=1.0,
                   label=nome, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("nnz da Hessiana", color=TXT)
    ax.set_ylabel("tempo por iteração do CG (ms)", color=TXT)
    ax.set_title("Tempo médio por iteração do CG, com transferências", color=TXT, fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    estilo(ax)
    fig.tight_layout()
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def grafico_decomp(res, arq, k=12):
    r = res[res["gpu_t_solve"].notna()].sort_values("nnz").tail(k)
    if r.empty:
        return
    fig, axs = plt.subplots(1, 2, figsize=(12, 0.45 * len(r) + 1.8), sharey=True)
    nomes = list(r["problema"])
    y = np.arange(len(r))
    for ax, modo in zip(axs, ("cpu", "gpu")):
        ti = r["gpu_t_init"].values if modo == "gpu" else np.zeros(len(r))
        tp = r[f"{modo}_t_prep"].values - ti
        tc = r[f"{modo}_t_cg"].values
        tr = r[f"{modo}_t_solve"].values - ti - tp - tc
        partes = [("criação do contexto", ti), ("preparehv", tp), ("CG", tc), ("resto", tr)]
        esq = np.zeros(len(r))
        tot = r[f"{modo}_t_solve"].values
        sem = np.isnan(tot)                        # CPU estourou o limite: sem barra
        for (nome, v), cor in zip(partes, COR_DEC):
            frac = np.where(sem, 0, np.nan_to_num(v) / np.where(sem, 1, tot))
            ax.barh(y, frac, left=esq, color=cor, edgecolor="white", linewidth=2, height=0.7,
                    label=nome)
            esq += frac
        for yi in y[sem]:
            ax.text(0.02, yi, "não terminou em 1 h", va="center", fontsize=8, color=TXT2)
        ax.set_xlim(0, 1)
        ax.set_title(f"{modo.upper()}: fração de t_solve", color=TXT, fontsize=10)
        estilo(ax)
        ax.grid(False, axis="y")
    axs[0].set_yticks(y)
    axs[0].set_yticklabels(nomes, fontsize=8)
    h, l = axs[1].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle(f"Para onde vai o tempo ({len(r)} maiores problemas por nnz)", color=TXT, fontsize=11,
                 x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def grafico_escala(res, arq):
    r = res[(res["conjunto"] == "C") & res["speedup"].notna()].copy()
    if r.empty:
        return
    r["base"] = r["problema"].str.split(":").str[0]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for (base, g), cor, mk in zip(r.groupby("base", sort=False), COR_DEC, ("o", "s", "^", "D")):
        g = g.sort_values("nnz")
        ax.plot(g["nnz"], g["speedup"], color=cor, marker=mk, markersize=7, linewidth=2,
                markeredgecolor="white", label=base, zorder=3)
        ax.annotate(base, (g["nnz"].iloc[-1], g["speedup"].iloc[-1]), xytext=(6, 0),
                    textcoords="offset points", fontsize=8, color=TXT, va="center")
    ax.axhline(1.0, color=TXT2, linewidth=1, linestyle="--", zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("nnz da Hessiana", color=TXT)
    ax.set_ylabel("speedup  T_CPU / T_GPU", color=TXT)
    ax.set_title("Conjunto C: o mesmo problema em tamanhos crescentes", color=TXT, fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    estilo(ax)
    fig.tight_layout()
    fig.savefig(arq, dpi=150)
    plt.close(fig)


def main():
    arq = Path(sys.argv[1] if len(sys.argv) > 1 else "resultados/medicao/amd-rx9070xt.csv")
    maq = arq.stem
    df = pd.read_csv(arq)
    num = ["rep", "t_total", "n", "nbds", "istop", "ierr", "f", "gpsupn", "iter", "fcnt", "gcnt",
           "hcnt", "t_solve", "t_cpu", "t_init", "t_prep", "t_cg", "it_cg", "ncg", "nprep", "nnzh",
           "nnzface", "mem_alloc", "mem_dev"]
    for c in num:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    res = resume(df)
    amb_arq = arq.with_name(f"{maq}_ambiente.txt")
    amb = amb_arq.read_text() if amb_arq.exists() else ""
    base = arq.with_name(maq)
    res.to_csv(f"{base}_resumo.csv", index=False)
    Path(f"{base}_resumo.md").write_text(tabela_md(res, maq, amb))
    grafico_speedup(res, f"{base}_speedup_nnz.png")
    grafico_tcg(res, f"{base}_tcg_nnz.png")
    grafico_decomp(res, f"{base}_decomp.png")
    grafico_escala(res, f"{base}_escala_C.png")
    # analogos aos do Generic-SpMV-API-Benchmarks/CUTEst-Newton-CG-test (analyze_newton_cg.py)
    grafico_validacao(res, f"{base}_validacao.png")
    grafico_escalabilidade(res, f"{base}_escalabilidade.png")
    grafico_amdahl(res, f"{base}_amdahl.png")
    grafico_precisao(res, f"{base}_precisao.png")
    grafico_overhead(res, f"{base}_overhead.png")
    print(f"{len(res)} problemas; saida em {base}_*")


if __name__ == "__main__":
    main()
