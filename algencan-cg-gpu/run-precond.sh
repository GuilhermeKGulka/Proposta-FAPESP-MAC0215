#!/bin/bash
# Comparacao dos pre-condicionadores do CG (PRECOND = ref | semdiag | nenhum)
# no Algencan-CG sem aceleracao (ALGENCAN_ACEL=OFF), CPU e GPU.
#
#   source ../env_cutest.sh
#   LIMITE=300 ./run-precond.sh lista_precond.txt
#
# Tudo em sequencia (sem execucoes em paralelo, para nao afetar os tempos):
# para cada problema, roda as tres variantes, cada uma em GPU e CPU, via
# run-medicao.sh com um build por variante (build/pc_<v>), configurado uma vez
# com as opcoes da variante (ficam no cache do CMake). Saida em
# resultados/pc_<v>.csv; retomavel (resultados/pc_<v>.done).
set -u
cd "$(dirname "$0")"
LISTA=${1:?uso: ./run-precond.sh lista.txt}
export LIMITE=${LIMITE:-300}
VARS=${VARS:-ref semdiag nenhum}
[ -z "${CUTEST:-}" ] && { echo "rode: source ../env_cutest.sh"; exit 1; }
ulimit -s unlimited
primeiro=$(grep -v '^ *$' "$LISTA" | head -1)
for v in $VARS; do
  b=build/pc_$v
  if [ ! -f "$b/CMakeCache.txt" ]; then
    mkdir -p "$b"
    cmake --preset amd-medicao -B "$b" -DPROBLEM="$primeiro" -DALGENCAN_ACEL=OFF -DPRECOND="$v" > "$b/config.log" 2>&1 \
      || { echo "falhou configurar $v"; exit 1; }
  fi
done
tmp=$(mktemp)
while read -r prob; do
  [ -z "$prob" ] && continue
  echo "$prob" > "$tmp"
  for v in $VARS; do
    BUILD=build/pc_$v MAQUINA=pc_$v MODOS="gpu cpu" ./run-medicao.sh "$tmp"
    amb=resultados/pc_${v}_ambiente.txt
    grep -q '^variante:' "$amb" 2>/dev/null || echo "variante: ALGENCAN_ACEL=OFF, PRECOND=$v" >> "$amb"
  done
done < "$LISTA"
rm -f "$tmp"
