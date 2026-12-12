#!/bin/bash
# Reproduz, na CPU, a rodada dos pre-condicionadores (11/12/2026): para cada
# problema da lista, compila (compila.sh) e roda as tres variantes do
# pre-condicionador, sem a aceleracao Newton-KKT, em sequencia (sem execucoes
# em paralelo, para nao afetar os tempos).
#
#   source <...>/env_cutest.sh
#   ALG=<...>/algencan-4.0.0/sources GCG=<...>/gencan-cg-standalone/sources \
#   LIMITE=300 ./roda_cpu.sh dados/lista_precond.txt
#   python3 compara.py cpu.csv dados          # tabelas e conferencia
#
#   LIMITE: tempo maximo por execucao, em s (padrao 300; 0 = sem limite)
#   VARS: variantes (padrao "ref semdiag nenhum")
#   ACEL: OFF (padrao, como na rodada) | ON
#
# Saida: cpu.csv (uma linha por problema e variante; retomavel: o que ja esta
# no cpu.csv e pulado) e exec/<variante>/trab_<PROBLEMA>/ com a saida completa
# (saida.txt) de cada execucao.
set -u
AQUI=$(cd "$(dirname "$0")" && pwd)
LISTA=$(realpath "${1:?uso: ./roda_cpu.sh lista.txt}")
LIMITE=${LIMITE:-300}
VARS=${VARS:-ref semdiag nenhum}
export ACEL=${ACEL:-OFF}
: "${ALG:?defina ALG}" "${GCG:?defina GCG}"
[ -z "${CUTEST:-}" ] && { echo "carregue o ambiente do CUTEst"; exit 1; }
ulimit -s unlimited
CSV=$AQUI/cpu.csv
[ -f "$CSV" ] || echo "problema,var,status,t_wall,t_cpu,istop,ierr,n,mp,f,csupn,nlpsupn,outiter,totiter" > "$CSV"

while read -r prob; do
  case "$prob" in ''|\#*) continue ;; esac
  for v in $VARS; do
    grep -q "^$prob,$v," "$CSV" && continue
    d=$AQUI/exec/$v
    mkdir -p "$d"
    echo -n "$prob $v: "
    if ! (cd "$d" && PRECOND=$v "$AQUI/compila.sh" "$prob" > "compila_$prob.log" 2>&1); then
      echo "falhou compilar (exec/$v/compila_$prob.log)"
      echo "$prob,$v,falhou_compilar,,,,,,,,,,," >> "$CSV"
      continue
    fi
    t=$d/trab_$prob
    if [ "$LIMITE" -gt 0 ]; then
      (cd "$t" && timeout "$LIMITE" ./algencan_cg > saida.txt 2>&1); rc=$?
    else
      (cd "$t" && ./algencan_cg > saida.txt 2>&1); rc=$?
    fi
    if [ $rc -eq 124 ]; then
      st=timeout
    elif [ -f "$t/tabline.txt" ]; then
      st=ok
    else
      st=falhou
    fi
    if [ "$st" = ok ]; then
      tw=$(grep 'Wall-clock time in seconds' "$t/saida.txt" | awk '{print $NF}')
      # tabline.txt do driver original: istop ierr tcpu n m+p f csupn ssupn
      # nlpsupn bdsvio outiter totiter ... (expoentes com D)
      campos=$(sed 's/D/E/g' "$t/tabline.txt" | awk -v tw="$tw" \
        '{printf "%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s", tw,$3,$1,$2,$4,$5,$6,$7,$9,$11,$12}')
      echo "$prob,$v,ok,$campos" >> "$CSV"
      echo "ok ($(echo "$campos" | cut -d, -f1) s, istop $(echo "$campos" | cut -d, -f3))"
    else
      echo "$prob,$v,$st,,,,,,,,,,," >> "$CSV"
      echo "$st"
    fi
    rm -f "$t"/*.o "$t"/*.mod
  done
done < "$LISTA"
