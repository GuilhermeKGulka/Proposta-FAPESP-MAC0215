# Gera reuniao-2026-12-11/index.html a partir das rodadas em resultados/
# (lidas por ../tabela_mestra.py, que sabe onde esta cada variante).
# Uso (em algencan-cg-gpu/): ../.venv/bin/python -W ignore reuniao-2026-12-11/gera.py
# Comparacao principal: Algencan 4.0 de referencia (com aceleracao Newton-KKT)
# x Algencan com Gencan-CG na GPU, a mesma aceleracao e J^T J sem montar (gnj).
# Secundario: versoes anteriores e sem a aceleracao.
import sys, html, datetime
from pathlib import Path
import numpy as np
import pandas as pd

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parent))
from tabela_mestra import carrega  # noqa: E402

LIM_GNK = 300.0   # limite da rodada gpunk (s)
LIM_GNJ = 120.0   # limite da rodada gpunkjv (s)
MIN_PRINC = 0.1   # tabela principal: Algencan >= 0,1 s
MIN_SEC = 1.0     # tabela secundaria: Algencan >= 1 s
DENSO = 100.0     # hlest/n acima disso: H_L + rho J^T J "densa"


def num(x, d=2):
    if pd.isna(x):
        return "–"
    if x >= 100:
        s = f"{x:,.0f}".replace(",", ".")
    elif x >= 10:
        s = f"{x:.1f}"
    else:
        s = f"{x:.{d}f}"
    return s.replace(".", ",") if x < 100 else s


def tempo(D, p, k, lim=None):
    st = D.at[p, k + "_st"]
    if pd.isna(st):
        return '<td class="na">não rodou</td>'
    if st == "timeout":
        return f'<td class="na">&gt; {num(D.at[p, k + "_tt"], 0)} (limite)</td>'
    if st == "jtj":
        return '<td class="na">JᵀJ não cabe</td>'
    if st != "ok":
        return f'<td class="na">{html.escape(st)}</td>'
    marca = "" if D.at[p, k + "_kkt"] else " †"
    return f"<td>{num(D.at[p, k + '_t'])}{marca}</td>"


def razao(D, p, k):
    """tempo(k) / tempo(Algencan); colorido so com KKT nos dois."""
    if D.at[p, k + "_st"] != "ok" or D.at[p, "ref_st"] != "ok":
        return '<td class="na">–</td>'
    r = D.at[p, k + "_t"] / D.at[p, "ref_t"]
    s = num(r) + "×"
    if not (D.at[p, k + "_kkt"] and D.at[p, "ref_kkt"]):
        return f'<td class="na">{s}</td>'
    return f'<td class="{"up" if r < 1 else "down"}">{s}</td>'


def linha(D, p, cols):
    return f"<tr><td>{p}</td>" + "".join(cols) + "</tr>"


PARTES = [("aval", "Avaliações"), ("nkkt", "Newton-KKT (MA57)"), ("cg", "CG"),
          ("prep", "Prep. da Hessiana"), ("resto", "Resto")]


def divisao_tempo():
    """Tabelas da divisao do t_solve (rodada 2026-12-11_divisao-tempo):
    por problema (GPU, com o tempo da CPU ao lado) e a soma por modo."""
    arq = AQUI.parent / "resultados" / "rodadas" / "2026-12-11_divisao-tempo" / "resultados.csv"
    d = pd.read_csv(arq)
    d = d[d.status == "ok"].copy()
    d["aval"] = d.t_eval
    d["nkkt"] = d.t_nkkt - d.t_eval_nk
    d["cg"] = d.t_cg
    d["prep"] = d.t_prep
    d["resto"] = d.t_solve - d.aval - d.nkkt - d.cg - d.prep
    g = d[d.modo == "gpu"].set_index("problema")
    c = d[d.modo == "cpu"].set_index("problema")
    pct = lambda x, k: f"{100 * x[k] / x.t_solve:.0f}%"
    linhas = []
    for p, x in g.iterrows():
        maior = max((k for k, _ in PARTES), key=lambda k: x[k])
        cels = "".join(f'<td{" class=\"down\"" if k == maior else ""}>{pct(x, k)}</td>' for k, _ in PARTES)
        st = lambda i: "KKT" if int(i) in (0, 1) else f"não (istop {int(i)})"
        fim = st(x.istop) if int(x.istop) == int(c.at[p, "istop"]) else f"GPU {st(x.istop)}, CPU {st(c.at[p, 'istop'])}"
        cls = "up" if fim == "KKT" else "na"
        linhas.append(f'<tr><td>{p}</td><td class="{cls}">{fim}</td><td>{num(x.t_solve)}</td><td>{num(c.at[p, "t_solve"])}</td>'
                      f"<td>{int(x.totiter)} / {int(c.at[p, 'totiter'])}</td>{cels}</tr>")
    soma = []
    kk = [p for p in g.index if int(g.at[p, "istop"]) in (0, 1) and int(c.at[p, "istop"]) in (0, 1)]
    nk = len(kk)
    for nome, x in ((f"GPU, todos ({len(g)})", g), (f"CPU, todos ({len(c)})", c),
                    (f"GPU, só os {nk} com KKT", g.loc[kk]), (f"CPU, só os {nk} com KKT", c.loc[kk])):
        tot = x[[k for k, _ in PARTES]].sum() / x.t_solve.sum()
        soma.append(f"<tr><td>{nome}</td><td>{num(x.t_solve.sum(), 1)}</td>"
                    + "".join(f"<td>{100 * tot[k]:.0f}%</td>" for k, _ in PARTES) + "</tr>")
    return "".join(linhas), "".join(soma), len(g)


def main():
    D = carrega()
    lista = [l.split()[0] for l in (AQUI.parent / "lista_newtkkt.txt").read_text().splitlines() if l.strip()]
    g = D[D.gnk_st.notna()]
    feitos, total = len(g), len(lista)
    ok = g[(g.gnk_st == "ok") & (g.ref_st == "ok")]
    amb = ok[ok.gnk_kkt & ok.ref_kkt]
    amb01 = amb[amb.ref_t >= MIN_PRINC]
    r01 = amb01.gnk_t / amb01.ref_t
    geo01 = float(np.exp(np.log(r01).mean())) if len(r01) else np.nan
    ganha01 = int((r01 < 1).sum())
    so_ref = int((g.ref_kkt & ~g.gnk_kkt).sum())
    so_gnk = int((~g.ref_kkt & g.gnk_kkt).sum())
    novos = int((g.gnk_kkt & ~g.gpu_kkt).sum())
    kkt_gnk, kkt_gpu, kkt_ref = int(g.gnk_kkt.sum()), int(g.gpu_kkt.sum()), int(g.ref_kkt.sum())
    to_gnk = g[g.gnk_st == "timeout"]
    ref_max_feito = g.ref_t.max()
    out_igual = int((ok.gnk_outiter == ok.ref_outiter).sum())

    # onde vai o tempo (Algencan >= 0,1 s, os dois terminaram)
    t = ok[ok.ref_t >= MIN_PRINC].copy()
    t["fora_cg"] = t.gnk_t - t.gnk_t_cg
    t["dens"] = t.gnk_hlest / t.gnk_n
    esp = t[t.dens < DENSO]
    den = t[t.dens >= DENSO]
    med = lambda s: float(s.median()) if len(s) else np.nan
    reg = dict(
        n_esp=len(esp), n_den=len(den),
        esp_tot=med(esp.gnk_t / esp.ref_t), esp_fora=med(esp.fora_cg / esp.ref_t),
        esp_cg=med(esp.gnk_t_cg / esp.gnk_t), esp_it=med(esp.gnk_totiter / esp.ref_totiter),
        den_tot=med(den.gnk_t / den.ref_t), den_fora=med(den.fora_cg / den.ref_t),
        den_cg=med(den.gnk_t_cg / den.gnk_t))
    exemplos = den.sort_values("ref_t", ascending=False).head(6)

    # versao atual: GPU + Newton-KKT + J^T J sem montar (gnj)
    listaj = [l.split()[0] for l in (AQUI.parent / "lista_gpunkjv.txt").read_text().splitlines() if l.strip()]
    J = D[D.gnj_st.notna()]
    okj = J[(J.gnj_st == "ok") & (J.ref_st == "ok")]
    ambj = okj[okj.gnj_kkt & okj.ref_kkt]
    rj = ambj.gnj_t / ambj.ref_t
    geoj = float(np.exp(np.log(rj).mean())) if len(rj) else np.nan
    # mesmos problemas, versao anterior (gnk) onde ela rodou
    cmp_ = J[(J.gnj_st == "ok") & (J.gnk_st == "ok")]
    rjk = cmp_.gnk_t / cmp_.gnj_t
    toj = J[J.gnj_st == "timeout"].sort_values("ref_t", ascending=False)
    P = J[J.gnj_st == "ok"].sort_values("ref_t", ascending=False)
    t1 = "".join(linha(D, p, [tempo(D, p, "ref"), tempo(D, p, "gnj"), razao(D, p, "gnj"),
                              tempo(D, p, "cnj"), tempo(D, p, "gnk")]) for p in P.index)
    t2 = "".join(linha(D, p, [tempo(D, p, "ref"), f'<td class="na">&gt; {num(LIM_GNJ, 0)}</td>',
                              tempo(D, p, "cnj"), tempo(D, p, "gnk")]) for p in toj.index)
    # GPU x CPU no MESMO algoritmo (Newton-KKT + J^T J sem montar), os dois com KKT
    gc = D[(D.gnj_st == "ok") & (D.cnj_st == "ok") & D.gnj_kkt & D.cnj_kkt]
    rgc = gc.cnj_t / gc.gnj_t
    # CPU terminou e GPU estourou, ou o contrario
    so_cpu = int(((D.cnj_st == "ok") & (D.gnj_st == "timeout")).sum())
    so_gpu = int(((D.gnj_st == "ok") & (D.cnj_st == "timeout")).sum())
    ncnj = int(D.cnj_st.notna().sum())
    # validacao CPU-jv x GPU-jv (sem Newton-KKT) no regime denso
    VL = [l.split()[0] for l in (AQUI.parent / "validacao_jv.txt").read_text().splitlines() if l.strip()]
    tv = "".join(linha(D, p, [tempo(D, p, "ref"), tempo(D, p, "gpu"), tempo(D, p, "vgj"), tempo(D, p, "vcj"),
                              f"<td>{int(D.at[p, 'vcj_outiter'])} / {int(D.at[p, 'vcj_totiter'])}</td>",
                              f"<td>{int(D.at[p, 'vgj_outiter'])} / {int(D.at[p, 'vgj_totiter'])}</td>"])
                 for p in VL if p in D.index and D.at[p, "vgj_st"] == "ok" and D.at[p, "vcj_st"] == "ok")
    tex = "".join(linha(D, p, [f"<td>{int(D.at[p, 'gnk_n']):,}</td>".replace(",", "."),
                               f"<td>{int(D.at[p, 'gnk_mp'])}</td>",
                               f"<td>{num(D.at[p, 'gnk_hlest'] / 1e6)} mi</td>",
                               tempo(D, p, "ref"), tempo(D, p, "gnk"),
                               f"<td>{num(D.at[p, 'gnk_t_cg'])}</td>"]) for p in exemplos.index)

    # secundario: sem aceleracao, Algencan >= 1 s
    S = D[(D.ref_t >= MIN_SEC)].sort_values("ref_t", ascending=False)
    t3 = "".join(linha(D, p, [tempo(D, p, "ref"), tempo(D, p, "gnk"), tempo(D, p, "gpu"), razao(D, p, "gpu"),
                              tempo(D, p, "cpu")]) for p in S.index)
    sa = D[(D.ref_t >= MIN_SEC) & (D.gpu_st == "ok") & D.gpu_kkt & D.ref_kkt]
    rs = sa.gpu_t / sa.ref_t
    sc = D[(D.ref_t >= MIN_SEC) & (D.gpu_st == "ok") & (D.cpu_st == "ok") & D.gpu_kkt & D.cpu_kkt]
    rc = sc.cpu_t / sc.gpu_t
    fora = [p for p in D.index if p not in lista]
    fora1 = D.loc[fora][D.loc[fora].ref_t >= MIN_SEC]

    tdiv, tdivsoma, ndiv = divisao_tempo()

    V = dict(
        TDIV=tdiv, TDIVSOMA=tdivsoma, NDIV=ndiv,
        AGORA=datetime.datetime.now().strftime("%d/%m %H:%M"),
        FEITOS=feitos, TOTAL=total, REFMAX=num(ref_max_feito),
        NAMB=len(amb01), GANHA=ganha01, GEO=num(geo01, 1), MED=num(float(r01.median()) if len(r01) else np.nan, 1),
        KKTGNK=kkt_gnk, KKTGPU=kkt_gpu, KKTREF=kkt_ref, NOVOS=novos, SOREF=so_ref, SOGNK=so_gnk,
        NTO=len(to_gnk), OUTIG=out_igual, NOK=len(ok), NP=len(P),
        NESP=reg["n_esp"], NDEN=reg["n_den"],
        ESPTOT=num(reg["esp_tot"], 1), ESPFORA=num(reg["esp_fora"], 2), ESPCG=f"{reg['esp_cg']*100:.0f}",
        ESPIT=num(reg["esp_it"], 1),
        DENTOT=num(reg["den_tot"], 1), DENFORA=num(reg["den_fora"], 1), DENCG=f"{reg['den_cg']*100:.0f}",
        NSEC=len(S), NSA=len(sa), SAG=int((rs < 1).sum()), SAMED=num(float(rs.median()), 1),
        NSC=len(sc), SCG=int((rc > 1).sum()), SCMED=num(float(rc.median()), 2),
        NFORA=len(fora), NFORA1=len(fora1),
        T1=t1, T2=t2, T3=t3, TEX=tex, TV=tv,
        JFEITOS=len(J), JTOTAL=len(listaj), JREFMIN=num(J.ref_t.min()) if len(J) else "–",
        JNAMB=len(ambj), JGANHA=int((rj < 1).sum()), JGEO=num(geoj, 2),
        JMED=num(float(rj.median()), 2) if len(rj) else "–",
        JKKT=int(J.gnj_kkt.sum()), JKKTREF=int(J.ref_kkt.sum()), JTO=len(toj), JNP=len(P),
        JNCMP=len(cmp_), JCMPG=int((rjk > 1).sum()), JCMPMED=num(float(rjk.median()), 1) if len(rjk) else "–",
        CFEITOS=ncnj, GCN=len(gc), GCG=int((rgc > 1).sum()),
        GCMED=num(float(rgc.median()), 2) if len(rgc) else "–",
        GCGEO=num(float(np.exp(np.log(rgc).mean())), 2) if len(rgc) else "–",
        SOCPU=so_cpu, SOGPU=so_gpu,
    )
    tpl = (AQUI / "pagina3.tpl.html").read_text()
    for k, v in V.items():
        tpl = tpl.replace("{{" + k + "}}", str(v))
    (AQUI / "index.html").write_text(tpl)
    print({k: v for k, v in V.items() if not k.startswith("T") or k not in ("T1", "T2", "T3", "TEX", "TV", "TDIV", "TDIVSOMA")})


if __name__ == "__main__":
    main()
