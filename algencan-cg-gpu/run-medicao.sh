#!/bin/bash
# Medicao do Algencan-CG (CPU e/ou GPU) em problemas CUTEst; adaptado de
# gencan-cg-standalone-gpu/run-medicao.sh.
#
#   source ../env_cutest.sh
#   PRESET=amd MAQUINA=amd-rx9070xt MODOS=gpu ./run-medicao.sh lista_tabela.txt
#
# Para cada problema da lista (NOME ou NOME:PARAM=valor): compila uma vez com o
# preset <PRESET>-medicao e roda os modos de MODOS (padrao "gpu cpu"), uma vez
# cada, sem aquecimento.
#   - modos: cpu, gpu (Algencan-CG: CG na CPU ou na GPU) e ma57 (Algencan
#     4.0.0 original). Os tres tem a aceleracao Newton-KKT (MA57, BLAS com 1
#     thread)
#   - BUILD: diretorio do build (padrao build/<PRESET>-medicao); use outro para
#     rodar em paralelo com uma rodada em andamento
#   - LIMITE (s) de tempo de parede por execucao; padrao 0 = sem limite
#   - pilha sem limite (ulimit -s unlimited): o Algencan usa vetores automaticos
# Cada problema recompila a partir dos fontes: nao edite sources/,
# ../gencan-cg-standalone-gpu/sources/ nem este script durante uma rodada.
# Saida: resultados/<MAQUINA>.csv (uma linha por execucao), retomavel por
# resultados/<MAQUINA>.done (cada linha "MODOS PROBLEMA"). Logs em build/<P>/logs/.
# Inicio e fim de cada execucao em resultados/<MAQUINA>_tempos.csv.
set -u
cd "$(dirname "$0")"
LISTA=${1:?uso: ./run-medicao.sh lista.txt}
PRESET=${PRESET:-amd}
MAQUINA=${MAQUINA:-$PRESET}
MODOS=${MODOS:-gpu cpu}
LIMITE=${LIMITE:-0}
P=${PRESET}-medicao
B=${BUILD:-build/$P}
OUT=resultados
ALVOS=$(for m in $MODOS; do printf "algencan_%s " "$m"; done)
export OPENBLAS_NUM_THREADS=1
CSV=$OUT/$MAQUINA.csv
DONE=$OUT/$MAQUINA.done
TEMPOS=$OUT/${MAQUINA}_tempos.csv
[ -z "${CUTEST:-}" ] && { echo "rode: source ../env_cutest.sh"; exit 1; }
mkdir -p "$OUT" "$B/logs"
touch "$DONE"
ulimit -s unlimited

CAMPOS="pname,n,mp,istop,ierr,f,csupn,ssupn,nlpsupn,bdsvio,outiter,totiter,fcnt,gcnt,ccnt,jcnt,hcnt,t_solve,t_cpu,t_init,t_prep,t_cg,it_cg,ncg,nprep,nnzh,nnzface,mem_alloc,mem_dev,hlnnzmax,nnzj,t_eval,t_nkkt,t_eval_nk"
[ -f "$CSV" ] || echo "maquina,problema,modo,status,t_total,$CAMPOS" > "$CSV"

AMB=$OUT/${MAQUINA}_ambiente.txt
if [ ! -f "$AMB" ]; then
  {
    echo "data: $(date -Iseconds)"
    echo "commit: $(git rev-parse --short HEAD) $(git diff --quiet || echo '(com alteracoes locais)')"
    echo "cpu: $(lscpu | grep 'Model name' | sed 's/.*: *//')"
    echo "memoria: $(free -g | awk '/Mem:/ {print $2 " GB"}')"
    echo "gfortran: $(gfortran --version | head -1)"
    (rocm-smi --showproductname 2>/dev/null | grep -i "card series") || nvidia-smi -L 2>/dev/null
    echo "preset: $P, MODOS=$MODOS, LIMITE=${LIMITE}s (0 = sem limite)"
  } > "$AMB"
fi

roda() {
  local modo=$1 log t0 t1 rc status tt linha
  log=$B/logs/${ROT}_${modo}.log
  rm -f "$B/medicao.txt"
  t0=$(date +%s.%N)
  if [ "$LIMITE" -gt 0 ]; then
    ( cd "$B" && timeout "$LIMITE" ./algencan_$modo ) > "$log" 2>&1
  else
    ( cd "$B" && ./algencan_$modo ) > "$log" 2>&1
  fi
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
  echo "$MAQUINA,$ROTCSV,$modo,$status,$tt,$linha" >> "$CSV"
  # inicio e fim (epoch) de cada execucao, para cruzar com o monitora_carga.sh
  [ -f "$TEMPOS" ] || echo "problema,modo,inicio,fim" > "$TEMPOS"
  echo "$ROTCSV,$modo,$t0,$t1" >> "$TEMPOS"
  LC_ALL=C printf "   %-3s: %-7s %10.3f s\n" "$modo" "$status" "$tt"
}

for prob in $(grep -v '^#' "$LISTA"); do
  ROTCSV=${prob//,/+}
  ROT=${ROTCSV//[:=+]/_}
  grep -qxF "$MODOS $prob" "$DONE" && continue
  echo "===== $prob  ($(date '+%d/%m %H:%M'))"
  if ! cmake --preset "$P" -B "$B" -DPROBLEM="$prob" > "$B/logs/${ROT}_build.log" 2>&1 || \
     ! cmake --build "$B" --target $ALVOS >> "$B/logs/${ROT}_build.log" 2>&1; then
    echo "   falhou compilar (ver $B/logs/${ROT}_build.log)"
    echo "$MAQUINA,$ROTCSV,-,falhou_compilar," >> "$CSV"
  else
    for modo in $MODOS; do
      roda $modo
    done
  fi
  echo "$MODOS $prob" >> "$DONE"
done
echo "run-medicao: fim de $LISTA ($(date '+%d/%m %H:%M'))"
