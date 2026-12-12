#!/usr/bin/env python3
"""Tabelas da comparacao dos pre-condicionadores (ref, semdiag, nenhum).

uso:
  python3 compara.py dados            # so a nossa rodada (CPU e GPU)
  python3 compara.py dados cpu.csv    # mais a rodada local (roda_cpu.sh) e a
                                      # conferencia dela contra a nossa CPU

dados/pc_<v>.csv: a nossa rodada de 11/12/2026 (run-medicao.sh, colunas
t_solve, istop, outiter, totiter, f, it_cg...). cpu.csv: saida do roda_cpu.sh.
So a biblioteca padrao do Python. Saida em Markdown, na saida padrao.
KKT = execucao terminada com istop 0 ou 1.
"""
import csv
import math
import sys
from pathlib import Path

VARS = ["ref", "semdiag", "nenhum"]


def num(x, tipo=float):
    try:
        return tipo(float(x))
    except (TypeError, ValueError):
        return None


def reg(status, t, istop, outiter, totiter, f, itcg=None):
    r = dict(status=status, t=num(t), istop=num(istop, int), outiter=num(outiter, int),
             totiter=num(totiter, int), f=num(f), itcg=num(itcg, int))
    r["kkt"] = status == "ok" and r["istop"] in (0, 1)
    return r


def carrega_nossos(pasta):
    """(problema, modo, var) -> registro, da nossa rodada."""
    idx, ordem = {}, []
    for v in VARS:
        with open(Path(pasta) / f"pc_{v}.csv") as fh:
            for x in csv.DictReader(fh):
                idx[(x["problema"], x["modo"], v)] = reg(
                    x["status"], x["t_solve"], x["istop"], x["outiter"], x["totiter"],
                    x["f"], x["it_cg"])
                ordem.append(x["problema"])
    return idx, list(dict.fromkeys(ordem))


def carrega_local(arq):
    idx, ordem = {}, []
    with open(arq) as fh:
        for x in csv.DictReader(fh):
            idx[(x["problema"], "local", x["var"])] = reg(
                x["status"], x["t_wall"], x["istop"], x["outiter"], x["totiter"], x["f"])
            ordem.append(x["problema"])
    return idx, list(dict.fromkeys(ordem))


def celula(r):
    if r is None:
        return "–"
    if r["status"] == "timeout":
        return "estouro"
    if r["status"] != "ok":
        return r["status"]
    s = f"{r['t']:.3g} s ({r['totiter']}"
    s += f"/{r['itcg']})" if r["itcg"] is not None else ")"
    return s if r["kkt"] else f"{s} ‡{r['istop']}"


def resumo(idx, probs, modo, titulo):
    probs = [p for p in probs if all((p, modo, v) in idx for v in VARS)]
    print(f"### {titulo}: {len(probs)} problemas\n")
    print("| Variante | KKT | sem KKT | estouro | tempo somado nos KKT das 3 (s) "
          "| média geométrica da razão contra ref | mais rápida que ref |")
    print("|---|---|---|---|---|---|---|")
    todos = [p for p in probs if all(idx[(p, modo, v)]["kkt"] for v in VARS)]
    for v in VARS:
        xs = [idx[(p, modo, v)] for p in probs]
        kkt = sum(x["kkt"] for x in xs)
        to = sum(x["status"] == "timeout" for x in xs)
        soma = sum(idx[(p, modo, v)]["t"] for p in todos)
        if v == "ref":
            mg, rap = "1", "–"
        else:
            ambos = [p for p in probs if idx[(p, modo, v)]["kkt"] and idx[(p, modo, "ref")]["kkt"]]
            rs = [idx[(p, modo, v)]["t"] / idx[(p, modo, "ref")]["t"] for p in ambos]
            mg = f"{math.exp(sum(map(math.log, rs)) / len(rs)):.2f}" if rs else "–"
            rap = f"{sum(r < 1 for r in rs)}/{len(rs)}"
        print(f"| {v} | {kkt} | {len(xs) - kkt - to} | {to} | {soma:.1f} | {mg} | {rap} |")
    print(f"\n(tempo somado nos {len(todos)} problemas em que as três chegam a KKT; "
          "razão nos problemas em que a variante e a ref chegam a KKT)\n")
    print("| Problema | " + " | ".join(VARS) + " |")
    print("|---" * (len(VARS) + 1) + "|")
    for p in probs:
        rs = [idx[(p, modo, v)] for v in VARS]
        kt = [r["t"] for r in rs if r["kkt"]]
        cs = []
        for r in rs:
            c = celula(r)
            cs.append(f"**{c}**" if r["kkt"] and r["t"] == min(kt) else c)
        print(f"| {p} | " + " | ".join(cs) + " |")
    print("\ncélula: tempo de parede (iterações internas/iterações do CG); "
          "‡istop: terminou sem KKT; negrito: a mais rápida entre as que chegam a KKT\n")


def confere(nossos, local, probs):
    """Rodada local contra a nossa CPU: istop, iteracoes e f."""
    print("### Conferência: rodada local contra a nossa CPU\n")
    iguais, difs, razoes = 0, [], []
    for p in probs:
        for v in VARS:
            a, b = local.get((p, "local", v)), nossos.get((p, "cpu", v))
            if a is None or b is None:
                continue
            if a["status"] != "ok" or b["status"] != "ok":
                if a["status"] != b["status"]:
                    difs.append(f"| {p} | {v} | {a['status']} | {b['status']} | |")
                continue
            df = abs(a["f"] - b["f"]) / max(1.0, abs(b["f"]))
            if (a["istop"], a["outiter"], a["totiter"]) == (b["istop"], b["outiter"], b["totiter"]) \
                    and df <= 1e-8:
                iguais += 1
                razoes.append(a["t"] / b["t"])
            else:
                difs.append(f"| {p} | {v} | istop {a['istop']}, {a['outiter']}/{a['totiter']} it "
                            f"| istop {b['istop']}, {b['outiter']}/{b['totiter']} it | {df:.1e} |")
    print(f"Execuções com mesmo istop, mesmas iterações externas/internas e f dentro de 1e-8: "
          f"**{iguais}**; diferentes: **{len(difs)}**.")
    if razoes:
        mg = math.exp(sum(map(math.log, razoes)) / len(razoes))
        print(f"Tempo local / nosso nas iguais (média geométrica): {mg:.2f}.")
    if difs:
        print("\n| Problema | Variante | local | nossa CPU | dif. relativa em f |")
        print("|---|---|---|---|---|")
        print("\n".join(difs))
    print()


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    nossos, probs = carrega_nossos(sys.argv[1])
    print("## Nossa rodada (11/12/2026, sem aceleração, limite 300 s)\n")
    resumo(nossos, probs, "cpu", "CPU")
    resumo(nossos, probs, "gpu", "GPU")
    if len(sys.argv) > 2:
        local, probs_l = carrega_local(sys.argv[2])
        print("## Rodada local (roda_cpu.sh)\n")
        resumo(local, probs_l, "local", "CPU local")
        confere(nossos, local, probs_l)


if __name__ == "__main__":
    main()
