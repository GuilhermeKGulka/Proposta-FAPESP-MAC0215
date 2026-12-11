#!/bin/bash
# Compila o Algencan 4.0.0 com o Gencan-CG no subproblema (so CPU, sem HIP e
# sem CMake), a partir dos fontes originais mais os patches deste diretorio,
# para um problema CUTEst.
#
#   source <...>/env_cutest.sh          # CUTEST, SIFDECODE, MASTSIF, MYARCH
#   ALG=<...>/algencan-4.0.0/sources GCG=<...>/gencan-cg-standalone/sources \
#   ACEL=OFF PRECOND=semdiag ./compila.sh AUG3DQP
#   (cd trab_AUG3DQP && ulimit -s unlimited && ./algencan_cg)
#
#   ALG: sources/ do Algencan 4.0.0, com a HSL (hsl/lib/libhsl.a, hsl/inc) e a
#        BLAS (blas/lib) ja compiladas pelo Makefile dele
#   GCG: sources/ do Gencan-CG de referencia (lssit.f90, cgm.f90, gencan.f90)
#   ACEL: ON (padrao, com a aceleracao Newton-KKT) | OFF (sem)
#   PRECOND: ref (padrao) | semdiag | nenhum
#
# Os fontes sao copiados para trab_<PROBLEMA>/ e os patches aplicados la; os
# originais nao sao tocados.
set -eu
PROB=${1:?uso: ./compila.sh PROBLEMA}
ALG=${ALG:?defina ALG (sources/ do Algencan 4.0.0)}
GCG=${GCG:?defina GCG (sources/ do Gencan-CG de referencia)}
ACEL=${ACEL:-ON}
PRECOND=${PRECOND:-ref}
AQUI=$(cd "$(dirname "$0")" && pwd)
[ -z "${CUTEST:-}" ] && { echo "carregue o ambiente do CUTEst"; exit 1; }

DEFS=""
[ "$ACEL" = "OFF" ] && DEFS="$DEFS -DALGENCAN_SEM_ACEL"
case "$PRECOND" in
  ref) ;;
  semdiag) DEFS="$DEFS -DLSSIT_PRECOND_SEMDIAG" ;;
  nenhum) DEFS="$DEFS -DLSSIT_SEM_PRECOND" ;;
  *) echo "PRECOND deve ser ref, semdiag ou nenhum"; exit 1 ;;
esac

T=trab_$PROB
rm -rf "$T"; mkdir -p "$T/sources/algencan" "$T/sources/interfaces/cutest" "$T/gencancg"
cp "$ALG"/algencan/{algencan,feasgencan,memev,lss,newtkkt}.f90 "$T/sources/algencan/"
cp "$ALG/interfaces/cutest/algencanma-forcutest.f90" "$T/sources/interfaces/cutest/"
cp "$GCG"/{lssit,cgm,gencan}.f90 "$T/gencancg/"
(cd "$T" && patch -s -p1 < "$AQUI/algencan-cg.patch")
(cd "$T/gencancg" && patch -s -p1 < "$AQUI/precond.patch")

cd "$T"
"$SIFDECODE/bin/sifdecoder" "$MASTSIF/$PROB.SIF" > sifdecoder.log
F="gfortran -O3 -cpp -ffree-line-length-none $DEFS -I$ALG/hsl/inc -I$CUTEST/modules/$MYARCH/double"
$F -c gencancg/lssit.f90 gencancg/cgm.f90 gencancg/gencan.f90
$F -c sources/algencan/memev.f90 sources/algencan/lss.f90 sources/algencan/newtkkt.f90
$F -c sources/algencan/feasgencan.f90 sources/algencan/algencan.f90
$F -c sources/interfaces/cutest/algencanma-forcutest.f90
$F -o algencan_cg algencanma-forcutest.o algencan.o feasgencan.o newtkkt.o lss.o \
   memev.o gencan.o cgm.o lssit.o ELFUN.f GROUP.f RANGE.f $( [ -f EXTER.f ] && echo EXTER.f ) \
   "$CUTEST/objects/$MYARCH/double/libcutest.a" "$ALG/hsl/lib/libhsl.a" -L"$ALG/blas/lib" -lblas
echo "ok: $T/algencan_cg (ACEL=$ACEL, PRECOND=$PRECOND)"
