#!/bin/bash
# Benchmark CPU x GPU do Algencan-CG: configura um build com a variante pedida
# (uma vez; as opcoes ficam no cache do CMake) e chama o run-medicao.sh, que
# roda GPU e CPU de cada problema em sequencia.
#
#   source ../env_cutest.sh
#   LIMITE=1800 ./run-bench.sh lista_bench.txt                # rodada principal
#   LIMITE=300 MAQUINA=bench_teste ./run-bench.sh lista.txt   # teste curto
#
# Variaveis: PRESET (amd|nvidia, padrao amd; usa <PRESET>-medicao), ACEL
# (OFF|ON, padrao OFF), PRECOND (ref|semdiag|nenhum, padrao semdiag), LIMITE
# (s, padrao 1800), MODOS (padrao "gpu cpu"), MAQUINA (padrao
# <PRESET>_bench_<precond>[_acel]), KERNEL_FLAGS (flags extras do hipcc para os
# kernels, ex.: -arch=sm_120 na NVIDIA; so vale na primeira configuracao do
# build), MONITOR (1: grava a carga da maquina em resultados/<MAQUINA>_carga.csv;
# 0 desliga). Build em build/<MAQUINA>. Saida em
# resultados/<MAQUINA>.csv, retomavel (resultados/<MAQUINA>.done).
set -u
cd "$(dirname "$0")"
LISTA=${1:?uso: ./run-bench.sh lista.txt}
export PRESET=${PRESET:-amd}
ACEL=${ACEL:-OFF}
PRECOND=${PRECOND:-semdiag}
export LIMITE=${LIMITE:-1800}
export MODOS=${MODOS:-gpu cpu}
suf=""; [ "$ACEL" = ON ] && suf=_acel
export MAQUINA=${MAQUINA:-${PRESET}_bench_${PRECOND}${suf}}
export BUILD=build/$MAQUINA
[ -z "${CUTEST:-}" ] && { echo "rode: source ../env_cutest.sh"; exit 1; }
if pgrep -f "run-(medicao|precond)\.sh" > /dev/null; then
  echo "ja ha uma rodada ativa (run-medicao/run-precond); abortando"; exit 1
fi
primeiro=$(grep -v -e '^#' -e '^ *$' "$LISTA" | head -1)
if [ ! -f "$BUILD/CMakeCache.txt" ]; then
  mkdir -p "$BUILD"
  cmake --preset "${PRESET}-medicao" -B "$BUILD" -DPROBLEM="$primeiro" \
    -DALGENCAN_ACEL="$ACEL" -DPRECOND="$PRECOND" -DKERNEL_FLAGS="${KERNEL_FLAGS:-}" \
    > "$BUILD/config.log" 2>&1 \
    || { echo "falhou configurar (ver $BUILD/config.log)"; exit 1; }
fi
# carga da maquina durante a rodada (MONITOR=0 desliga): outros usuarios
# disputando a CPU ou a GPU ficam registrados para a analise
if [ "${MONITOR:-1}" != 0 ]; then
  ./monitora_carga.sh "resultados/${MAQUINA}_carga.csv" 10 &
  MON=$!
  trap 'kill $MON 2>/dev/null' EXIT
  trap 'exit 143' TERM INT
fi
./run-medicao.sh "$LISTA"
amb=resultados/${MAQUINA}_ambiente.txt
grep -q '^variante:' "$amb" 2>/dev/null || \
  echo "variante: PRESET=$PRESET, ALGENCAN_ACEL=$ACEL, PRECOND=$PRECOND, KERNEL_FLAGS=${KERNEL_FLAGS:-}, lista $LISTA" >> "$amb"
