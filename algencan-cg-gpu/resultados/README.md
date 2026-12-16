# Resultados do Algencan-CG

Todas as rodadas foram feitas na máquina AMD: RX 9070 XT, Ryzen 9 7900, 30 GB, gfortran 16.2.1. Os problemas são do CUTEst, da lista da `table-nlp.txt`. O tempo é de parede (`t_solve` = chamada ao Algencan; `t_total` = processo inteiro).

## Estrutura

- `rodadas/<data>_<nome>/`: uma pasta por rodada encerrada, com:
  - `resultados.csv`: uma linha por execução, com as colunas do `medicao.txt`;
  - `feitos.done`: controle de retomada do `run-medicao.sh`;
  - `ambiente.txt`: data, commit, máquina, preset, limite e observações;
  - `*.log`: a saída do `run-medicao.sh`. Os logs de cada execução ficam em `build/<dir>/logs/`, fora do git;
  - `resumo.*`, quando houver.
- `amd-<variante>.{csv,done}` e `amd-<variante>_ambiente.txt` na raiz de `resultados/`: rodadas **ativas**. O `run-medicao.sh` escreve aqui, e a rodada é movida para `rodadas/` quando termina.
- `tabela_mestra.csv`: uma linha por problema e um grupo de colunas por variante (`<v>_st`, `_istop`, `_kkt`, `_t`, `_tt`, `_outiter`, `_totiter`, `_f`), em ordem decrescente de tempo do Algencan. É gerada por `../tabela_mestra.py`, que também diz onde está cada variante.
- `analises/<data>/`: resumos, controles e gráficos derivados.

## Rodadas

| Pasta (ou arquivo ativo) | Variante (chave na tabela mestra) | Binário e macros | Lista | Limite | Situação |
|---|---|---|---|---|---|
| `rodadas/2026-12-08_validacao` | — | `algencan_cpu` × `algencan_gpu` | `validacao.txt` (22) | 600 s | encerrada |
| `rodadas/2026-12-08_gpu-sem-acel` | `gpu`: GPU-CG, JᵀJ montado, sem Newton-KKT | `algencan_gpu` | `lista_tabela.txt` (733) | 1800 s | encerrada |
| `rodadas/2026-12-10_algencan-ref` | `ref`: Algencan 4.0.0 (Newton-KKT, MA57) | `algencan_ma57` (`ALGENCAN_REF`) | `lista_tabela.txt` (733) | 1800 s | encerrada. No início rodou em paralelo com a GPU |
| `rodadas/2026-12-10_cpu-sem-acel` | `cpu`: CPU-CG, JᵀJ montado, sem Newton-KKT | `algencan_cpu` | `lista_cpu.txt` (563) | 1800 s | encerrada |
| `rodadas/2026-12-10_gpu-nk` | `gnk`: GPU-CG + Newton-KKT, JᵀJ montado | `algencan_gpunk` (`ALGENCAN_NEWTKKT`) | `lista_newtkkt.txt` (627) e depois `lista_fora.txt` (68) | 300 s | pausada (505 feitos), substituída pela `gnj` |
| `rodadas/2026-12-11_validacao-jv` | `vcj`/`vgj`: CPU × GPU, JᵀJ sem montar, sem Newton-KKT | `algencan_cpujv` × `algencan_gpujv` (`ALGENCAN_JTJV`) | `validacao.txt` (parcial) e `validacao_jv.txt` (12) | 300 s | encerrada |
| `rodadas/2026-12-11_gpu-nk-jv` | `gnj`: GPU-CG + Newton-KKT, JᵀJ sem montar | `algencan_gpunkjv` (`ALGENCAN_NEWTKKT` + `ALGENCAN_JTJV`) | `lista_gpunkjv.txt` (376, Algencan ≥ 0,1 s, decrescente) | 120 s | pausada em 11/12 05:54 (155 feitos, até Algencan ≈ 4 s) |
| `rodadas/2026-12-11_cpu-jv-sem-acel` | `cpj`: CPU-CG, JᵀJ sem montar, sem Newton-KKT | `algencan_cpujv` (`ALGENCAN_JTJV`) | `lista_gpunkjv.txt` | 120 s | interrompida com 5 feitos e substituída pela `cnj` |
| `rodadas/2026-12-11_cpu-nk-jv` | `cnj`: CPU-CG + Newton-KKT, JᵀJ sem montar (par de CPU da `gnj`) | `algencan_cpunkjv` (`ALGENCAN_NEWTKKT` + `ALGENCAN_JTJV`) | `lista_gpunkjv.txt` | 120 s | em paralelo com a `gnj`; pausada em 11/12 05:54 (95 feitos) |
| `rodadas/2026-12-11_precond-sem-acel` | `pc_ref`/`pc_semdiag`/`pc_nenhum`: pré-condicionadores do CG, sem Newton-KKT, CPU e GPU | `algencan_cpu`/`algencan_gpu` com `-DALGENCAN_ACEL=OFF -DPRECOND=<v>` | `lista_precond.txt` (32) | 300 s | completa, em sequência (`comparacao.md`) |
| `rodadas/2026-12-14_nvidia-bench-semdiag` | benchmark CPU × GPU na **NVIDIA** (RTX 5070 Ti, Ryzen 7 9700X), sem Newton-KKT, `semdiag` | `algencan_cpu`/`algencan_gpu` com `-DALGENCAN_ACEL=OFF -DPRECOND=semdiag`, kernels `-arch=sm_120`, CUDA 12.9 | `lista_bench.txt` (118) | 1800 s | completa (14–15/12, 9 h). **Máquina compartilhada:** 2–9 núcleos (de 16 lógicos) e 13,6 de 16 GB da GPU ocupados por outros usuários durante toda a rodada (`resultados_carga.csv`, `resultados_disputa.csv`). Tempos absolutos são pessimistas; repetir na AMD. Inclui o teste curto (`teste_*`) |

Desde 11/12, as macros `ALGENCAN_NEWTKKT` e `ALGENCAN_JTJV` não existem mais. A versão da `gnj` e da `cnj` é a única, e os alvos se chamam `algencan_gpu` e `algencan_cpu`. Os nomes nesta tabela são os da época de cada rodada.

## Observações

- Na `gpu-nk`, 62 problemas falharam ao compilar porque os fontes foram editados durante a rodada. As marcações foram retiradas, e esses problemas não estão no CSV.
- Na `gnj`, 5 problemas abortaram com `ierr -97` na primeira versão da fase de viabilidade. Foram retirados e refeitos (ver `../CHANGELOG.md`, 11/12).
- **Não edite fontes (`sources/`, `../gencan-cg-standalone-gpu/sources/`) com uma rodada ativa:** cada problema recompila. Também não edite o `run-medicao.sh` enquanto ele roda.
