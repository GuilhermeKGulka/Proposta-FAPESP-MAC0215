# Tabela mestra: uma linha por problema, um grupo de colunas por variante.
# Uso (em algencan-cg-gpu/): ../.venv/bin/python -W ignore tabela_mestra.py
#   -> resultados/tabela_mestra.csv
# As variantes e onde estao os resultados de cada uma ficam em VARIANTES; uma
# rodada ainda ativa e lida de resultados/<MAQUINA>.csv ate ser arquivada em
# resultados/rodadas/<data>_<nome>/resultados.csv (ver resultados/README.md).
import sys
from pathlib import Path
import pandas as pd

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"

# chave: (pasta da rodada ou MAQUINA ativa, modo no CSV ou None, descricao)
VARIANTES = {
    "ref": ("rodadas/2026-12-10_algencan-ref", None, "Algencan 4.0.0 (Newton-KKT, fatoracao MA57)"),
    "gnj": ("rodadas/2026-12-11_gpu-nk-jv|amd-gpunkjv", None,
            "GPU-CG + Newton-KKT, J^T J sem montar (algencan_gpunkjv)"),
    "cnj": ("rodadas/2026-12-11_cpu-nk-jv|amd-cpunkjv", None,
            "CPU-CG + Newton-KKT, J^T J sem montar (algencan_cpunkjv)"),
    "cpj": ("rodadas/2026-12-11_cpu-jv-sem-acel", None,
            "CPU-CG, J^T J sem montar, sem Newton-KKT (interrompida)"),
    "gnk": ("rodadas/2026-12-10_gpu-nk", None, "GPU-CG + Newton-KKT, J^T J montado (algencan_gpunk)"),
    "gpu": ("rodadas/2026-12-08_gpu-sem-acel", None, "GPU-CG, J^T J montado, sem Newton-KKT (algencan_gpu)"),
    "cpu": ("rodadas/2026-12-10_cpu-sem-acel", None, "CPU-CG, J^T J montado, sem Newton-KKT (algencan_cpu)"),
    "vcj": ("rodadas/2026-12-11_validacao-jv", "cpujv", "validacao: CPU-CG sem montar, sem Newton-KKT"),
    "vgj": ("rodadas/2026-12-11_validacao-jv", "gpujv", "validacao: GPU-CG sem montar, sem Newton-KKT"),
}
# Desde 11/12 (macros retiradas), os alvos algencan_cpu/algencan_gpu sao os da
# cnj/gnj; rodadas novas entram aqui com a chave que se quiser. O medicao.txt
# novo traz nnzj (nnz do Jacobiano) no lugar de hlest (estimativa de H_L + J^T J).
NUM = ["n", "mp", "hlest", "nnzj", "outiter", "totiter", "t_cg", "t_prep", "istop", "ierr"]


def real_fortran(s):
    """1.0D+00 -> 1.0E+00; expoente de 3 digitos sai sem a letra: 1.3-184."""
    s = s.replace("D", "E")
    if "E" not in s:
        i = max(s.rfind("-"), s.rfind("+"))
        if i > 0:
            s = s[:i] + "E" + s[i:]
    return float(s)


def arquivo(loc):
    """loc = "pasta|maquina": a pasta arquivada, se existir; senao a rodada ativa."""
    for alt in loc.split("|"):
        p = RES / alt / "resultados.csv"
        if p.exists():
            return p
        if (RES / f"{alt}.csv").exists():
            return RES / f"{alt}.csv"
    return RES / f"{loc.split('|')[-1]}.csv"


def le(k):
    loc, modo, _ = VARIANTES[k]
    a = arquivo(loc)
    if not a.exists():
        return None
    d = pd.read_csv(a, dtype=str)
    if modo:
        d = d[d.modo == modo]
    d = d[d.status != "falhou_compilar"]
    d = d.drop_duplicates("problema", keep="last").set_index("problema")
    o = pd.DataFrame(index=d.index)
    st = d["status"].copy()
    ierr = pd.to_numeric(d["ierr"], errors="coerce")
    # ierr /= 0: o algencan aborta antes de definir istop; -97 = J^T J nao coube
    st[(st == "ok") & (ierr == -97)] = "jtj"
    st[(st == "ok") & (ierr.fillna(0) != 0) & (ierr != -97)] = "ierr"
    o[k + "_st"] = st
    o[k + "_tt"] = pd.to_numeric(d["t_total"], errors="coerce")
    o[k + "_t"] = pd.to_numeric(d["t_solve"], errors="coerce")
    for c in NUM:
        o[k + "_" + c] = pd.to_numeric(d[c], errors="coerce") if c in d else float("nan")
    o[k + "_kkt"] = ((st == "ok") & o[k + "_istop"].isin([0, 1])).astype(bool)
    o[k + "_f"] = d["f"].map(lambda s: real_fortran(s) if isinstance(s, str) and s.strip() else float("nan"))
    return o


def carrega():
    tabs = [t for t in (le(k) for k in VARIANTES) if t is not None]
    D = pd.concat(tabs, axis=1)
    for k in VARIANTES:
        if k + "_st" not in D:
            D[k + "_st"] = pd.NA
            D[k + "_kkt"] = False
            for c in ["tt", "t", "f"] + NUM:
                D[f"{k}_{c}"] = float("nan")
        D[k + "_kkt"] = D[k + "_kkt"].fillna(False).astype(bool)
    return D


def main():
    D = carrega()
    # tamanho do problema: da primeira variante que terminou
    for c in ["n", "mp", "hlest"]:
        D[c] = pd.concat([D[f"{k}_{c}"] for k in VARIANTES], axis=1).bfill(axis=1).iloc[:, 0]
    cols = ["n", "mp", "hlest"]
    for k in VARIANTES:
        cols += [f"{k}_st", f"{k}_istop", f"{k}_kkt", f"{k}_t", f"{k}_tt", f"{k}_outiter", f"{k}_totiter", f"{k}_f"]
    T = D[cols].sort_values("ref_t", ascending=False)
    T.index.name = "problema"
    T.to_csv(RES / "tabela_mestra.csv", float_format="%.6g")
    print(f"{len(T)} problemas -> resultados/tabela_mestra.csv")
    for k, (loc, _, desc) in VARIANTES.items():
        st = T[f"{k}_st"].dropna()
        print(f"  {k}: {len(st):4d} rodados, {int(T[k + '_kkt'].sum()):4d} KKT, "
              f"{int((st == 'timeout').sum()):3d} timeout  ({desc}; {arquivo(loc).relative_to(AQUI)})")


if __name__ == "__main__":
    sys.exit(main())
