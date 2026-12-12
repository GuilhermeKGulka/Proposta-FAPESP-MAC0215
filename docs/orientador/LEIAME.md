# Pacote: pré-condicionador do CG no Algencan com Gencan-CG

Pacote de 12/12/2026. Contém tudo o que é preciso para aplicar as mudanças no Algencan 4.0.0, reproduzir a comparação dos pré-condicionadores e conferir o resultado contra a nossa rodada. **Comece pelo `PRECOND.md`**: ele traz a questão, as hipóteses, os resultados e as perguntas.

## Conteúdo

| Caminho | O que é |
|---|---|
| `PRECOND.md` | A questão, o que os patches fazem, as hipóteses, os resultados e as perguntas. |
| `resultados.md` | As tabelas completas da nossa rodada (CPU e GPU, por problema). |
| `codigos-base/` | Os dois códigos originais, exatamente como os usamos: `algencan-4.0.0/` e `gencan-cg-standalone/`. Não inclui a HSL, que tem licença própria. |
| `algencan-cg.patch`, `precond.patch` | As mudanças: o Gencan-CG no Algencan 4.0.0 e as variantes do pré-condicionador. |
| `compila.sh` | Compila um problema CUTEst, só CPU, a partir dos originais mais os patches. |
| `roda_cpu.sh` | Roda a lista inteira na CPU: três variantes por problema, em sequência. |
| `compara.py` | Monta as tabelas e confere a rodada local contra a nossa. Usa só a biblioteca padrão do Python. |
| `dados/` | A nossa rodada de 11/12/2026: `pc_{ref,semdiag,nenhum}.csv`, a lista dos 32 problemas, o ambiente (máquina, compilador) e a comparação. |
| `codigo-gpu/` | O nosso código completo (CMake, CPU e GPU): `algencan-cg-gpu/` e `gencan-cg-standalone-gpu/`. Só é necessário para reproduzir a parte GPU. |

## Reproduzir a parte CPU (a que importa para a questão)

Pré-requisitos:
- o Algencan 4.0.0 compilado pelo `Makefile` dele, com a HSL em `sources/hsl/` e a BLAS em `sources/blas/`. Pode ser o de `codigos-base/algencan-4.0.0/`, depois de colocar a HSL;
- CUTEst e SIFDecode, com `CUTEST`, `SIFDECODE`, `MASTSIF` e `MYARCH` definidos;
- gfortran e Python 3.

```bash
ALG=<...>/algencan-4.0.0/sources            # com hsl/ e blas/ compiladas
GCG=$PWD/codigos-base/gencan-cg-standalone/sources
export ALG GCG

# um problema, para conferir (EG3: ref ~95 s, semdiag ~0,7 s)
ACEL=OFF PRECOND=semdiag ./compila.sh EG3
(cd trab_EG3 && ulimit -s unlimited && ./algencan_cg | tail -30)

# a rodada inteira: 32 problemas x 3 variantes, limite de 300 s
LIMITE=300 ./roda_cpu.sh dados/lista_precond.txt
python3 compara.py dados cpu.csv > comparacao_local.md
```

O `roda_cpu.sh` escreve o `cpu.csv` e pode ser interrompido e retomado: o que já está no `cpu.csv` é pulado. A saída completa de cada execução fica em `exec/<variante>/trab_<PROBLEMA>/saida.txt`. Na nossa máquina, a rodada inteira levou cerca de 75 min de execução, mais a compilação de cada problema. Quase todo esse tempo está nos problemas que estouram ou chegam perto do limite.

**Conferência esperada.** A CPU é determinística. Com o mesmo compilador e as mesmas flags (`-O3`), cada execução deve repetir a nossa: o mesmo `istop`, as mesmas iterações externas e internas e o mesmo `f` dentro de 1e-8. A seção "Conferência" do `compara.py` conta as execuções iguais e lista as diferentes.

Testamos este pacote assim na nossa máquina, com EG3, AUG3DQP e HIMMELBJ: as 9 execuções saíram iguais às da rodada, e o tempo ficou em 0,97 vez o nosso. Com outro gfortran ou outra BLAS, pequenas diferenças de arredondamento podem mudar as iterações em problemas sensíveis. Os tempos dependem da máquina; o que deve se manter são as razões entre as variantes.

## Reproduzir a parte GPU (opcional)

A parte GPU exige ROCm ou CUDA, hipfort e CMake ≥ 3.21. O `codigo-gpu/` é o nosso repositório, reduzido a esses dois diretórios.

1. Coloque o Algencan 4.0.0, com a HSL compilada, em `codigo-gpu/algencan-4.0.0/algencan-4.0.0/sources`. O CMake procura a HSL nesse caminho. Um link simbólico basta.
2. Rode os comandos abaixo:

```bash
cd codigo-gpu/algencan-cg-gpu
cmake --preset amd-medicao -B build/t -DPROBLEM=EG3 -DALGENCAN_ACEL=OFF -DPRECOND=semdiag \
      -DKERNEL_FLAGS="--offload-arch=<gfx...>"
cmake --build build/t --target algencan_cpu algencan_gpu
cd build/t && ulimit -s unlimited && ./algencan_gpu && cat medicao.txt

# a rodada inteira (CPU e GPU), como a nossa
LIMITE=300 ./run-precond.sh lista_precond.txt
```

O CMake também lê `CUTEST`, `SIFDECODE`, `MASTSIF` e `MYARCH` do ambiente.

As opções do CMake que correspondem às macros são `ALGENCAN_ACEL=ON|OFF` e `PRECOND=ref|semdiag|nenhum`.

**Atenção:** com restrições, o CG na GPU não é determinístico entre execuções. A suspeita é a ordem das somas no SpMV do hipSPARSE. As iterações e os tempos da GPU variam de uma execução para outra. No EG3 com `semdiag`, por exemplo, uma execução teve 414 iterações internas e outra teve 198. Para conferir números, use a CPU.
