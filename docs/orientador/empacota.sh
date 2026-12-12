#!/bin/bash
# Monta o pacote para o orientador: docs/orientador/pacote-precond.tar.gz
# (fora do git), com uma pasta precond-algencan-cg/ contendo os documentos,
# patches e scripts deste diretorio, os codigos originais (codigos-base/, do
# codigos-base.tar.gz, sem a HSL), a nossa rodada (dados/) e o nosso codigo
# CPU/GPU no commit atual (codigo-gpu/, via git archive: sem resultados, sem
# builds e sem alteracoes locais nao commitadas).
set -eu
AQUI=$(cd "$(dirname "$0")" && pwd)
RAIZ=$(cd "$AQUI/../.." && pwd)
RODADA=$RAIZ/algencan-cg-gpu/resultados/rodadas/2026-12-11_precond-sem-acel
SAIDA=$AQUI/pacote-precond.tar.gz
TMP=$(mktemp -d)
P=$TMP/precond-algencan-cg
mkdir -p "$P/codigos-base" "$P/dados" "$P/codigo-gpu"

cp "$AQUI"/{LEIAME.md,PRECOND.md,resultados.md,algencan-cg.patch,precond.patch,compila.sh,roda_cpu.sh,compara.py} "$P/"
tar xzf "$AQUI/codigos-base.tar.gz" -C "$P/codigos-base"
cp "$RODADA"/pc_{ref,semdiag,nenhum}.csv "$RODADA"/pc_*_ambiente.txt \
   "$RODADA"/lista_precond.txt "$RODADA"/comparacao.md "$P/dados/"
git -C "$RAIZ" archive --format=tar HEAD algencan-cg-gpu gencan-cg-standalone-gpu \
    ':(exclude)algencan-cg-gpu/resultados' ':(exclude)algencan-cg-gpu/reuniao-*' \
    ':(exclude)gencan-cg-standalone-gpu/resultados' | tar x -C "$P/codigo-gpu"

# a HSL nunca vai no pacote
if find "$P" -ipath '*hsl*' \( -name '*.f' -o -name '*.f90' -o -name '*.a' \) | grep -q .; then
  echo "ERRO: fonte ou biblioteca da HSL no pacote"; rm -rf "$TMP"; exit 1
fi
tar czf "$SAIDA" -C "$TMP" precond-algencan-cg
rm -rf "$TMP"
echo "ok: $SAIDA ($(du -h "$SAIDA" | cut -f1), commit $(git -C "$RAIZ" rev-parse --short HEAD))"
