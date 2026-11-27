#!/bin/bash
# Medicao justa de desempenho CPU x GPU (docs/MEDICAO.md).
#
#   source ../env_cutest.sh
#   PRESET=amd MAQUINA=amd-rx9070xt CONJ=B ./run-medicao.sh grandes_bound.txt
#
# Cada linha da lista e um problema, opcionalmente com parametros do SIF
# (POWER:N=1000, OBSTCLAE:PX=141,PY=141). Para cada problema: compila uma vez
# com o preset <PRESET>-medicao (macro GENCAN_TIMING) e roda REPS repeticoes
# (padrao 1), intercalando CPU e GPU. Sem aquecimento: cada execucao e um
# processo novo e, nas medicoes de 26/11/2026, o rep 0 ficou dentro da variacao
# das demais repeticoes (desvio < 3%).
#   - limite de LIMITE s (3600) de tempo de parede por execucao: status "timeout";
#     se um modo estoura ou falha, nao e repetido
#   - sem ulimit de tempo de CPU
#   - MODOS (padrao "cpu gpu") escolhe os modos; ex.: MODOS=gpu para completar um
#     problema cujo lado CPU ja foi registrado a mao no CSV
# Saida: resultados/medicao/<MAQUINA>.csv (uma linha por execucao). O problema so
# entra no CSV quando todas as suas execucoes terminam; os ja feitos ficam em
# resultados/medicao/<MAQUINA>.done e sao pulados (retomavel).
set -u
cd "$(dirname "$0")"
LISTA=${1:?uso: ./run-medicao.sh lista.txt}
PRESET=${PRESET:-amd}
MAQUINA=${MAQUINA:-$PRESET}
CONJ=${CONJ:-?}
REPS=${REPS:-1}
MODOS=${MODOS:-cpu gpu}
LIMITE=${LIMITE:-3600}
P=${PRESET}-medicao
B=build/$P
OUT=resultados/medicao
CSV=$OUT/$MAQUINA.csv
DONE=$OUT/$MAQUINA.done
[ -z "${CUTEST:-}" ] && { echo "rode: source ../env_cutest.sh"; exit 1; }
mkdir -p "$OUT" "$B/logs"
touch "$DONE"

CAMPOS="pname,n,nbds,istop,ierr,f,gpsupn,iter,fcnt,gcnt,hcnt,t_solve,t_cpu,t_init,t_prep,t_cg,it_cg,ncg,nprep,nnzh,nnzface,mem_alloc,mem_dev"
[ -f "$CSV" ] || echo "maquina,conjunto,problema,modo,rep,status,t_total,$CAMPOS" > "$CSV"

# ambiente (uma vez por maquina)
AMB=$OUT/${MAQUINA}_ambiente.txt
if [ ! -f "$AMB" ]; then
  {
    echo "data: $(date -Iseconds)"
    echo "commit: $(git rev-parse --short HEAD) $(git diff --quiet || echo '(com alteracoes locais)')"
    echo "cpu: $(lscpu | grep 'Model name' | sed 's/.*: *//')"
    echo "governador: $(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null)"
    echo "memoria: $(free -g | awk '/Mem:/ {print $2 " GB"}')"
    echo "gfortran: $(gfortran --version | head -1)"
    echo "hipcc: $(hipcc --version 2>/dev/null | head -3 | tr '\n' ' ')"
    (rocm-smi --showproductname 2>/dev/null | grep -i "card series") || nvidia-smi -L 2>/dev/null
    echo "preset: $P, REPS=$REPS (sem aquecimento), LIMITE=${LIMITE}s"
  } > "$AMB"
fi

# roda um modo uma vez; escreve uma linha CSV em $TMPCSV e o t_total em $ULT
roda() {
  local modo=$1 rep=$2 log t0 t1 rc status tt linha
  log=$B/logs/${ROT}_${modo}_${rep}.log
  rm -f "$B/medicao.txt"
  t0=$(date +%s.%N)
  ( cd "$B" && timeout "$LIMITE" ./cutestma_$modo ) > "$log" 2>&1
  rc=$?
  t1=$(date +%s.%N)
  tt=$(LC_ALL=C awk -v a="$t0" -v b="$t1" 'BEGIN { printf "%.6f", b - a }')
  if [ $rc -eq 124 ]; then
    status=timeout; linha=""
  elif [ -f "$B/medicao.txt" ]; then
    status=ok; linha=$(sed 's/^ *//; s/  */,/g' "$B/medicao.txt")
  else
    status=falhou; linha=""
  fi
  echo "$MAQUINA,$CONJ,$ROTCSV,$modo,$rep,$status,$tt,$linha" >> "$TMPCSV"
  ULT=$tt
  ULTST=$status
  LC_ALL=C printf "   %-3s rep %d: %-7s %10.3f s\n" "$modo" "$rep" "$status" "$tt"
}

for prob in $(grep -v '^#' "$LISTA"); do
  ROTCSV=${prob//,/+}                 # virgula nao pode ir no CSV
  ROT=${ROTCSV//[:=+]/_}              # nome de arquivo
  grep -qxF "$CONJ $prob" "$DONE" && continue
  echo "===== [$CONJ] $prob  ($(date +%H:%M))"
  TMPCSV=$B/logs/${ROT}.csv.parcial
  : > "$TMPCSV"
  if ! cmake --preset "$P" -DPROBLEM="$prob" > "$B/logs/${ROT}_build.log" 2>&1 || \
     ! cmake --build --preset "$P" --target cutestma_cpu cutestma_gpu >> "$B/logs/${ROT}_build.log" 2>&1; then
    echo "   falhou compilar (ver $B/logs/${ROT}_build.log)"
    echo "$MAQUINA,$CONJ,$ROTCSV,-,-,falhou_compilar,," >> "$TMPCSV"
  else
    declare -A ativo=([cpu]=1 [gpu]=1)
    for ((r = 1; r <= REPS; r++)); do
      for modo in $MODOS; do
        if [ "${ativo[$modo]}" = 1 ]; then
          roda $modo $r
          [ "$ULTST" = ok ] || ativo[$modo]=0
        fi
      done
    done
  fi
  cat "$TMPCSV" >> "$CSV"
  echo "$CONJ $prob" >> "$DONE"
done
echo "run-medicao: fim de $LISTA ($(date +%H:%M))"
