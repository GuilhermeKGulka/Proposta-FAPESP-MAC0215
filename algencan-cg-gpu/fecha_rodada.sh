#!/bin/bash
# Arquiva uma rodada terminada do run-medicao.sh e regenera as analises.
#
#   ./fecha_rodada.sh <MAQUINA> <pasta>        ex.: ./fecha_rodada.sh amd-gpunkjv 2026-12-11_gpu-nk-jv
#
# Move resultados/<MAQUINA>.{csv,done} e _ambiente.txt para
# resultados/rodadas/<pasta>/{resultados.csv,feitos.done,ambiente.txt}, junto com
# rodada_<modo>.log, se existir. Recusa se a rodada ainda estiver rodando.
# Depois regenera resultados/tabela_mestra.csv e a pagina da reuniao
# (reuniao-2026-12-11/index.html). Nao faz commit nem publica.
set -eu
cd "$(dirname "$0")"
MAQ=${1:?uso: ./fecha_rodada.sh MAQUINA pasta}
PASTA=${2:?uso: ./fecha_rodada.sh MAQUINA pasta}
R=resultados
D=$R/rodadas/$PASTA

for p in $(pgrep -f "run-medicao.sh" || true); do
  if tr '\0' '\n' < /proc/$p/environ 2>/dev/null | grep -qx "MAQUINA=$MAQ"; then
    echo "fecha_rodada: $MAQ ainda esta rodando (pid $p)"; exit 1
  fi
done
[ -f "$R/$MAQ.csv" ] || { echo "fecha_rodada: nao achei $R/$MAQ.csv"; exit 1; }
[ -e "$D" ] && { echo "fecha_rodada: $D ja existe"; exit 1; }

mkdir -p "$D"
mv "$R/$MAQ.csv" "$D/resultados.csv"
[ -f "$R/$MAQ.done" ] && mv "$R/$MAQ.done" "$D/feitos.done"
[ -f "$R/${MAQ}_ambiente.txt" ] && mv "$R/${MAQ}_ambiente.txt" "$D/ambiente.txt"
modo=${MAQ#amd-}
[ -f "rodada_$modo.log" ] && mv "rodada_$modo.log" "$D/"
echo "fecha_rodada: $MAQ -> $D ($(($(wc -l < "$D/resultados.csv") - 1)) linhas)"

PY=../.venv/bin/python
$PY -W ignore tabela_mestra.py 2>&1 | grep -v "sys.prefix\|sys.exec_prefix"
$PY -W ignore reuniao-2026-12-11/gera.py 2>&1 | grep -v "sys.prefix\|sys.exec_prefix" | cut -c1-300
echo "fecha_rodada: atualize a tabela de rodadas em resultados/README.md"
