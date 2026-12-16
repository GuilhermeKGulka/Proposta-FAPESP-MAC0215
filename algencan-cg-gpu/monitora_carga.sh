#!/bin/bash
# Registra a carga da maquina durante uma rodada (para marcar, na analise, os
# problemas que rodaram com a CPU ou a GPU disputadas por outros usuarios).
#
#   ./monitora_carga.sh <saida.csv> [intervalo_s]      (o run-bench.sh o liga)
#
# Uma linha a cada intervalo (padrao 10 s):
#   epoch, load1 (load average de 1 min), cpu_ocup (% de CPU ocupada no
#   intervalo, todos os nucleos), ncpu, gpu_util (%), gpu_mem_usada,
#   gpu_mem_total (MiB, a GPU inteira), gpu_mem_outros (MiB dos processos de
#   computacao que nao sao algencan_*), outros (processos de outros usuarios
#   com mais de 50% de CPU media desde o inicio do processo, "usuario:comando:%cpu" separados por ';').
# Na AMD (sem nvidia-smi) as colunas da GPU ficam vazias.
set -u
OUT=${1:?uso: ./monitora_carga.sh saida.csv [intervalo_s]}
INT=${2:-10}
EU=$(id -un)
NCPU=$(nproc)
[ -f "$OUT" ] || echo "epoch,load1,cpu_ocup,ncpu,gpu_util,gpu_mem_usada,gpu_mem_total,gpu_mem_outros,outros" > "$OUT"

cpu_tempos() { awk '/^cpu / {ocioso=$5+$6; total=0; for (i=2;i<=NF;i++) total+=$i; print ocioso, total}' /proc/stat; }
read -r oc0 tot0 < <(cpu_tempos)
while true; do
  sleep "$INT"
  read -r oc1 tot1 < <(cpu_tempos)
  ocup=$(awk -v a="$oc0" -v b="$oc1" -v c="$tot0" -v d="$tot1" \
         'BEGIN { dt = d - c; if (dt > 0) printf "%.1f", 100 * (1 - (b - a) / dt); else print "" }')
  oc0=$oc1; tot0=$tot1
  load1=$(cut -d' ' -f1 /proc/loadavg)
  gutil=""; gmem=""; gtot=""; gout=""
  if command -v nvidia-smi > /dev/null; then
    IFS=', ' read -r gutil gmem gtot < <(nvidia-smi --query-gpu=utilization.gpu,memory.used,memory.total \
                                          --format=csv,noheader,nounits 2>/dev/null | head -1)
    gout=$(nvidia-smi --query-compute-apps=process_name,used_memory --format=csv,noheader,nounits 2>/dev/null \
           | awk -F', *' '$1 !~ /algencan_/ { s += $2 } END { print s + 0 }')
  fi
  # pcpu primeiro e comm por ultimo (nomes de processo podem ter espaco);
  # o %cpu do ps e a media desde o inicio do processo, nao instantaneo
  outros=$(ps -eo pcpu,user:32,comm --no-headers 2>/dev/null \
           | awk -v eu="$EU" '$2 != eu && $1 + 0 > 50 { c = $3; for (i = 4; i <= NF; i++) c = c "_" $i;
                                                       printf "%s%s:%s:%s", sep, $2, c, $1; sep=";" }')
  echo "$(date +%s),$load1,$ocup,$NCPU,$gutil,$gmem,$gtot,$gout,\"$outros\"" >> "$OUT"
done
