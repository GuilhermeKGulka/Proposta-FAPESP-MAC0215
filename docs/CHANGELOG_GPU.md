# CHANGELOG GPU — diferenças entre o Gencan de referência e o Gencan CPU/GPU

> Objetivo: reduzir a dívida cognitiva. Quem conhece o Gencan original (`gencan-cg-standalone/`) deve conseguir entender, por este arquivo, tudo o que mudou em `gencan-cg-standalone-gpu/` e por quê.
> Começou na fase 6 (22/11/2026, branch `fase6`). Plano: `docs/FASE6.md`. Decisões gerais: `docs/PLANO.md` §5.

## Como usar

- **Referência:** `gencan-cg-standalone/` fica intocado. Toda entrada compara com ele.
- **Quando atualizar:** todo commit que mexe no código GPU, ou em arquivos compartilhados com a CPU, acrescenta uma entrada aqui.
- **Ordem:** as entradas ficam em ordem cronológica, a mais nova no fim. O §"Estado atual" resume o resultado líquido e é reescrito quando muda.

Formato de cada entrada:

```
### AAAA-MM-DD — título curto (commit abc1234)
- Arquivo/rotina: ...
- O que mudou (em relação a gencan-cg-standalone/): ...
- Por quê: ...
- Validação: teste(s) rodado(s) e resultado.
```

## Linha de base (antes da fase 6)

O código da fase 5 validada, no commit `ddf53fd` (`main`), é o ponto de partida. Nele, a GPU vive em arquivos paralelos:
- `gencan_gpu.f90`: cópia de `gencan.f90`, trocando `preparehv` + `cgm` por `hess_csr_update` + `cgm_gpu` e passando um `ctx`;
- `cutestma_gpu.f90`: cópia de `cutestma.f90`;
- `hess_csr.f90`: monta o CSR da face na GPU;
- `cgm_gpu.f90`, `cgm_kernels.cpp`, `hipsparse_generic.f90`.

`lssit.f90`, `cgm.f90`, `gencan.f90` e `cutestma.f90` dentro de `gencan-cg-standalone-gpu/sources/` são idênticos aos da referência.

Resultados de referência (os da fase 6 serão comparados com eles):
- **CUTEst:** `pequena.txt` (7 problemas) com `precond` igual nos dois lados, em `gencan-cg-standalone-gpu/resultados/table_{cpu,gpu}_fase5_{nopre,pre}.txt`.
  - ROSENBR, BDQRTIC, CRAGGLVY, EDENSCH, TORSION1 e OBSTCLAE têm `iter`/`fcnt`/`gcnt`/`hcnt` idênticos entre CPU e GPU.
  - BQPGAUSS diverge por arredondamento (97/90 sem precond, 89/118 com), com `f` igual a 1e-12. Ver PLANO §6 e §8.
- **Testes sintéticos:**
  - `test_hess_csr`: 5/5, erro ≤ 1.6e-16;
  - `test_cgm_gpu`: 9/9, erro relativo em `d` ≤ 1.5e-15.

## Estado atual

- **`lssit.f90`:** o tipo ganha `usegpu` (padrão `.true.`) e `gpu`, e `lssitend` libera a GPU. No modo GPU, o `preparehv` chama `lssit_gpu_prepare` **no lugar** da compactação na CPU. Tudo sob `#ifdef GENCAN_GPU`, e o resto do arquivo é idêntico à referência.
- **`lssit_gpu.f90` (novo):** Hessiana da face na GPU. Quando o padrão muda, monta o CSR com o espelho por contagem por linha, como os dois primeiros laços do `coo2csr` do orientador, mas com colocação fora do lugar, e grava `pos1/pos2`. A cada passo: envio dos `hne` valores + scatter. Faz também o SpMV.
- **`cgm.f90`:** desvio para `cgm_gpu` quando a Hessiana da face está na GPU (`#ifdef GENCAN_GPU`).
- **`cgm_gpu.f90`:** mesma assinatura do `cgm`, sem contexto próprio.
- **`gencan.f90`, `cutestma.f90`, `toyprob.f90`:** iguais à referência. O executável GPU sai do mesmo fonte, linkado contra a biblioteca `gencan_gpu`.
- **Removidos em 22/11/2026, com confirmação do usuário:** `gencan_gpu.f90`, `cutestma_gpu.f90`, `cutest_iface.f90`, `gencan_gpu_context.f90`. Continuam no histórico e no `main`. O `hess_csr.f90` fica só para a comparação de tempos.
- **Build:**
  - a GPU é opcional (`GENCAN_GPU` AUTO/ON/OFF), assim como o CUTEst;
  - preset `cpu` para compilar sem HIP;
  - `toyprob_cpu` voltou ao build.

## Entradas

### 2026-11-22 — início da fase 6
- Arquivo/rotina: `docs/CHANGELOG_GPU.md` (novo), branch `fase6`.
- O que mudou: nenhum código. Este arquivo foi criado e a linha de base registrada.
- Por quê: passo 1 do `docs/FASE6.md`.
- Validação: não se aplica.

### 2026-11-22 — CMake: GPU e CUTEst opcionais (fase 6, passo 2)
- **Arquivo/rotina:** `gencan-cg-standalone-gpu/CMakeLists.txt`, `CMakePresets.json`, comentário de `run-tests.sh`.
- **O que mudou (em relação a `gencan-cg-standalone/`):**
  - A referência não tem CMake: compila com `gfortran -O3` pelos scripts `compile.sh`/`run-cutest.sh`.
  - Aqui a opção `GENCAN_GPU` (`AUTO`/`ON`/`OFF`) decide se a parte GPU entra no build. `AUTO` procura o backend de `HIP_PLATFORM` e, se faltar algo, compila só a CPU com aviso.
  - A busca do backend é a mesma dos `Generic-SpMV-API-Benchmarks` (ROCm e CUDA), agora não fatal.
  - CUTEst opcional: sem `env_cutest.sh`, não há `cutestma_*`.
  - Novo alvo `toyprob_cpu`.
  - `lssit/cgm/gencan` são compilados com `-cpp` (`Fortran_PREPROCESS`) e grava seus módulos em `mod/cpu`. A parte GPU grava os seus em `mod/gpu`.
  - Presets: `amd`/`nvidia` com `GENCAN_GPU=ON` e o novo `cpu` com `OFF`.
- **Por quê:** pedido do orientador de que o mesmo pacote compile sem HIP. É também a base para compilar os mesmos fontes com e sem `-DGENCAN_GPU` (D2(b) do `docs/FASE6.md`). O CUTEst opcional permite compilar e rodar o `toyprob` sem instalar nada além do gfortran.
- **Validação (22/11/2026, RX 9070 XT):**
  - Preset `cpu` sem o ambiente do CUTEst: compila só `gencan_cpu` + `toyprob_cpu`, sem nada de HIP no `ldd`.
  - Bit a bit: a saída de `toyprob_cpu` e de `cutestma_cpu` (build `cpu`) é idêntica à da referência compilada pelos scripts dela, nos 7 problemas da `pequena.txt`. Só a linha de tempo foi ignorada.
  - `HIP_PLATFORM=nvidia` sem CUDA: em AUTO compila só a CPU e avisa "falta CUDA Toolkit"; em ON aborta.
  - amd AUTO com o pacote `hip` desabilitado (simulando ROCm incompleto): compila só a CPU, com aviso.
  - Preset `amd`: todos os alvos compilam; `run-tests.sh` dá 5/5 e 9/9; ROSENBR tem o mesmo `f` em CPU e GPU.
  - **[NÃO VERIFICADO]** build NVIDIA com CUDA (precisa da máquina com RTX 5070 Ti).

### 2026-11-22 — `lssit` guarda a Hessiana da face na GPU (fase 6, passo 3, primeira versão)
- **Arquivo/rotina:** `sources/lssit.f90` (`lssit_type`, `lssitini`, `lssitend`, `preparehv`), `sources/lssit_gpu.f90` (novo), `tests/test_hess_csr.f90`, `CMakeLists.txt`.
- **O que mudou (em relação a `gencan-cg-standalone/`):** sob `#ifdef GENCAN_GPU`:
  - `lssit_type` ganha `logical :: usegpu = .true.` e `type(lssit_gpu_type) :: gpu`;
  - `lssitini` aloca `hrow/hcol/hval` com `2*hnnzmax` quando `usegpu` (espaço do espelho);
  - `lssitend` chama `lssit_gpu_free`;
  - `preparehv`, depois da compactação original, chama `lssit_gpu_prepare` se `usegpu .and. truehp .and. compressed`. Essa rotina espelha o triângulo, roda o `coo2csr` do orientador in-place (código executável idêntico) e envia o CSR. Se o COO compactado for igual ao anterior, só os valores sobem. Depois disso o `lssit` não guarda mais um COO válido, e o produto `H v` da face fica só na GPU.
  - Sem a macro, o fonte é o original: o único texto fora de `#ifdef` é a variável `hcap = hnnzmax` no `lssitini`.
- **Por quê:**
  - D3 (estado no `lssit`) e D4 (`coo2csr`) do `docs/FASE6.md`.
  - O `usegpu` no tipo permite que os testes comparem GPU e CPU no mesmo executável, sem mudar assinaturas (D2(b)).
  - O ramo exige `compressed`, porque com restrições (`compressed = .false.`) o `computetruehv` soma termos do Jacobiano.
- **CMake:**
  - nova biblioteca provisória `gencan_gpu6`, com os mesmos `lssit/cgm/gencan.f90` compilados com `-DGENCAN_GPU` mais o `lssit_gpu.f90`, e módulos em `mod/gpu6`;
  - o `hess_csr.f90` virou a biblioteca `hesscsr`, usada só para comparação.
- **Validação (22/11/2026, RX 9070 XT):**
  - `test_hess_csr` parte A: 6/6, erro relativo ≤ 2.3e-16 contra `preparehv` + `computehv` da CPU. Cobre "mesmo padrão, valores novos" (padrão não refeito), face vazia e "mesma face, outra estrutura de COO" (padrão refeito).
  - `test_cgm_gpu`: 9/9 (caminho da fase 5).
  - Build `cpu`: saída idêntica à referência no `toyprob` e nos 7 problemas da `pequena.txt`.
- **Medição (D4), `test_hess_csr` parte B:** `n = 300000`, 900000 entradas fora da diagonal, face de 80% (`nfr = 239931`, `nnz = 1391954`). Tempo por passo de Newton com o padrão reaproveitado:

  | Caminho | Tempo |
  |---|---|
  | fase 6 (`preparehv` + espelho + `coo2csr` + envio) | **55,1 ms** |
  | `preparehv` só CPU | 23,7 ms |
  | fase 5 (`hess_csr_update`: envio do COO + scatter) | **1,06 ms** |

  O SpMV custa 0,066 ms (fase 6) e 0,061 ms (fase 5). Os dois CSR dão o mesmo `y` (diferença 4e-16).
  - Conclusão: esta versão é cerca de 50× mais cara por passo de Newton do que a fase 5. A compactação do `preparehv` original sozinha já custa 24 ms, e a fase 5 a evitava. Melhoria proposta no `docs/FASE6.md` §4.0.

### 2026-11-22 — `preparehv` no modo GPU parte do COO original (fase 6, passo 3, versão iv)
- **Arquivo/rotina:** `sources/lssit.f90` (`lssitini`, `preparehv`), `sources/lssit_gpu.f90`, `tests/test_hess_csr.f90`, `CMakeLists.txt`, `compare-cpu-ref.sh` (novo).
- **O que mudou (em relação a `gencan-cg-standalone/`):**
  - `preparehv`: o bloco `#ifdef GENCAN_GPU` foi para o **início**. No modo GPU (`usegpu .and. truehp .and. compressed`), ele chama `lssit_gpu_prepare` e retorna, sem executar a compactação do COO, que só serve ao `computehv` da CPU.
  - O COO do `lssit` não é mais alterado.
  - A capacidade da Hessiana no `lssitini` voltou a `hnnzmax`, como na referência.
  - `lssit_gpu_prepare`:
    - compara a estrutura do COO (`hne`, `hrow`, `hcol`) e a face com as da última montagem;
    - se mudou, `build_pattern` renumera e filtra pela face (regra do `preparehv`), espelha cada entrada fora da diagonal logo depois dela (a ordem dentro da linha do CSR não importa) e chama o `coo2csr` do orientador;
    - a adaptação do `coo2csr`: o vetor de valores reais virou um vetor inteiro com a origem de cada entrada (`+e` direta, `−e` espelhada). O resto do código executável é o original. Daí saem `pos1/pos2`, a posição no CSR de cada entrada do COO original;
    - a cada passo: envia os `hne` valores e espalha com `launch_scatter` (kernel da fase 5).
  - Toda a memória de host e device é alocada uma vez, na primeira chamada, com a capacidade máxima `(n, hnnzmax)`. Quando o padrão muda, só o descritor e o buffer do SpMV são refeitos.
- **Por quê:** a versão (i) custava 55 ms por passo, contra 1 ms da fase 5 (entrada anterior).
- **Validação (22/11/2026, RX 9070 XT):**
  - `test_hess_csr` parte A: 6/6, erro relativo ≤ 1.6e-16;
  - `test_cgm_gpu`: 9/9;
  - `compare-cpu-ref.sh` (build `cpu` contra a referência, `toyprob` + `pequena.txt`): 0 diferenças.
- **Medição (`test_hess_csr` parte B, `n = 300000`, `nnz = 1,39 M`, face de 80%):**

  | Caminho (ms) | mesmo padrão (por passo) | face nova |
  |---|---|---|
  | fase 6 (iv) | **1,7** | 46 (`build_pattern` 44, dos quais **`coo2csr` 32**; preprocess 1,3) |
  | fase 5 | 1,05 | 14 (preprocess 1,3) |
  | `preparehv` só CPU | 23,6 | 24 |

  - SpMV igual nos dois (0,065 ms) e com o mesmo resultado (diferença 2e-16).
  - Os 0,65 ms a mais por passo são a comparação da estrutura do COO. A fase 5 só comparava `hne` e a face.
  - Na face nova, o `coo2csr` in-place (permutação por ciclos, com acesso aleatório a três vetores) é cerca de 3× mais lento que a contagem fora do lugar da fase 5. Decisão em aberto no `docs/FASE6.md` §4.0.

### 2026-11-22 — montagem do CSR por contagem fora do lugar (fase 6, passo 3, opção b)
- **Arquivo/rotina:** `sources/lssit_gpu.f90` (`build_pattern`, `lssit_gpu_prepare`), `tests/test_hess_csr.f90`.
- **O que mudou:**
  - O `build_pattern` não chama mais a permutação in-place por ciclos do `coo2csr`. Ele mantém os dois primeiros laços do `coo2csr`: contar as entradas de cada linha (já com o espelho) e acumular o início de cada linha. Depois coloca cada entrada e seu espelho fora do lugar, com um cursor por linha (`alen`), e grava `pos1/pos2` no mesmo laço.
  - Saem os vetores de trabalho `wrow`/`wid` e a rotina `coo2csr` do módulo.
  - A comparação da estrutura no `lssit_gpu_prepare` virou um laço único com saída na primeira diferença.
- **Por quê:**
  - Decisão (b) do usuário, em 22/11/2026: na troca de face, o `coo2csr` in-place custava 32 ms dos 46 ms.
  - A versão com o `coo2csr` está guardada no branch `fase6-coo2csr` (commit `3e6c3a7`), para poder voltar.
  - A rotina original do orientador continua em `docs/coo2csr_orientador.f90`.
- **Validação (22/11/2026):** `test_hess_csr` parte A 6/6, erro ≤ 1.8e-16. O `y` do SpMV agora é idêntico ao da fase 5 (diferença 0), porque a ordem das entradas no CSR passou a ser a mesma.
- **Medição (`n = 300000`, `nnz = 1,39 M`):**

  | Caminho (ms) | Mesmo padrão | Face nova (`build_pattern`) |
  |---|---|---|
  | fase 6 (b) | 1,65 | 16,4 (13,7) |
  | fase 5 | 1,05 | 14,3 |

  - Os ~0,6 ms a mais por passo são a leitura da estrutura do COO na comparação: cerca de 19 MB, limitada pela banda de memória. O laço com saída antecipada não mudou isso.

### 2026-11-22 — `cgm` desvia para `cgm_gpu`; Gencan GPU a partir dos fontes originais (fase 6, passo 4, cobrindo boa parte do 5)
- **Arquivo/rotina:** `sources/cgm.f90` (`cgm`), `sources/cgm_gpu.f90`, `sources/lssit_gpu.f90`, `tests/test_cgm_gpu.f90`, `CMakeLists.txt`.
- **O que mudou (em relação a `gencan-cg-standalone/`):**
  - `cgm.f90`, sob `#ifdef GENCAN_GPU`: `use cgm_gpu_mod` e, no início do `cgm`, `if (lssit%gpu%active) then; call cgm_gpu(<mesmos argumentos>); return; end if`. O resto do `cgm` é o original.
  - `cgm_gpu.f90`:
    - perdeu o `ctx` (`cgm_gpu_ctx`, `cgm_gpu_init`, `cgm_gpu_free`), e a assinatura agora é **idêntica à do `cgm`**;
    - os vetores de device vêm de `lssit%gpu`; `p` e `hp` são a entrada e a saída do SpMV (`d_x`/`d_y`);
    - os vetores de host compactados pela face viraram locais, como os vetores automáticos do `cgm` original;
    - a lógica do CG não mudou.
  - `lssit_gpu.f90`:
    - guarda também os vetores de trabalho do CG, alocados uma vez na primeira chamada. Isso é necessário porque o `cgm` recebe o `lssit` como `intent(in)`: o CG não altera os ponteiros, só a memória do device;
    - ganhou contadores (chamadas de `preparehv`, padrões novos, tempo total), impressos ao liberar a GPU.
  - **`gencan.f90` não mudou.** O `lssitini` liga a GPU por padrão no build GPU, o `preparehv` manda a Hessiana para a GPU e o `cgm` desvia. O `cutestma_gpu` e o novo `toyprob_gpu` passam a ser compilados dos **mesmos** `cutestma.f90`/`toyprob.f90`, linkados contra a biblioteca `gencan_gpu`. Ela é o novo nome da `gencan_gpu6`, com os módulos em `mod/gencan_gpu`.
  - **Fora do build** (os arquivos ainda existem; a remoção depende de confirmação, no passo 6): `gencan_gpu.f90`, `cutestma_gpu.f90` e as bibliotecas `gpucore` e `gencan_gpu` antiga. O `hess_csr.f90` continua no build só para a comparação de tempos do `test_hess_csr`.
- **Por quê:** passo 4 do `docs/FASE6.md`. A estrutura fica por analogia: `preparehv` prepara a Hessiana da face (agora na GPU), e o `cgm` resolve o sistema (agora delegando ao `cgm_gpu`).
- **Validação (22/11/2026, RX 9070 XT):**
  - `test_cgm_gpu`: 9/9. Os dois lados chamam o mesmo `cgm`, um com `usegpu = .false.` e outro com a GPU. Mesmos `iter` e `cginfo`, `d` com erro ≤ 1e-15.
  - `test_hess_csr`: 6/6.
  - `compare-cpu-ref.sh`: 0 diferenças.
  - `HIP_PLATFORM=nvidia` em AUTO, sem CUDA: compila só a CPU.
  - **CUTEst, `pequena.txt` com `precond = .true.`:** CPU e GPU têm **todos os campos idênticos aos da fase 5** (`resultados/table_*_fase5_pre.txt`), exceto o tempo, em `f`, `gpsupn`, `iter`, `fcnt`, `gcnt` e `hcnt`. O BQPGAUSS inclusive, porque a ordem do CSR agora é a da fase 5. Os tempos são equivalentes. Tabelas em `resultados/table_{cpu,gpu}_fase6_pre.txt`.
- **Primeira amostra da medição (c)** (padrões novos / chamadas de `preparehv`):
  - sem caixa: 1/23 (ROSENBR), 1/10 (BDQRTIC), 1/14 (CRAGGLVY), 1/12 (EDENSCH);
  - com caixa: 109/111 (BQPGAUSS), 23/23 (TORSION1), 21/21 (OBSTCLAE).
  - Nos problemas com caixa, a face muda em praticamente todo passo de Newton. Ali o custo de montar o padrão é pago a cada passo, o que reforça a opção (b).

### 2026-11-22 — resumo do `preparehv` mostra o tamanho do padrão; medição (c)
- **Arquivo/rotina:** `sources/lssit_gpu.f90` (`lssit_gpu_free`).
- **O que mudou:** a linha `(GPU) preparehv: ...`, impressa ao liberar a GPU, agora mostra também `hne`, `nfr` e `nnz` do último padrão. Só aparece no build GPU.
- **Por quê:** interpretar o custo do `preparehv` nos benchmarks.
- **Validação:** `run-tests.sh` 6/6 e 9/9.
- **Medição (c)** (`grandes_bound.txt`, 18 problemas com caixa e `n ≥ 10000`; tabela no PLANO §6):
  - A GPU ganha de 2× a 8× onde há trabalho: ODNAMUR 449 → 88 s, WALL50 487 → 62 s, CYCLOOCTLS 6,0 → 2,6 s e DEGTRID 1,1 → 0,26 s.
  - Nos problemas que convergem em poucos passos, a GPU perde pelo custo fixo.
  - Divergências de `iter` no CYCLOOCTLS e no ODNAMUR foram atribuídas a arredondamento, com o controle de somas invertidas.
  - No ODNAMUR (`hne = 9,4 M`, face com `nnz = 3,9 M`), o `preparehv` custa 49 ms por passo, 14% do tempo GPU.

### 2026-11-22 — limpeza e validação final no AMD (fase 6, passos 6 e 7)
- **Arquivo/rotina:** removidos `compile.sh` e `run-cutest.sh` do diretório GPU (obsoletos); `README.md` reescrito.
- **Validação:**
  - `pequena.txt` com `precond = .false.`: CPU e GPU idênticas à fase 5 em todos os campos (`resultados/table_*_fase6_nopre.txt`), assim como já tinha acontecido com `precond = .true.`;
  - testes sintéticos 6/6 e 9/9;
  - build `cpu` idêntico à referência.
- **Pendente:** NVIDIA **[NÃO VERIFICADO]**.

### 2026-11-22 — NVIDIA: build e testes sintéticos
- **Arquivo/rotina:** nenhum código mudou. Documentado o `CMAKE_PREFIX_PATH` da máquina NVIDIA no README e no CLAUDE.md.
- **Validação:**
  - RTX 5070 Ti, gfortran 13.3: build completo com `--preset nvidia`;
  - `test_hess_csr` 6/6 e `test_cgm_gpu` 9/9, o que confirma que o cuSPARSE aceita colunas fora de ordem na linha do CSR;
  - CUTEst `pequena.txt` (`precond = .true.`): `iter`/`fcnt`/`gcnt`/`hcnt` idênticos entre CPU e GPU nos 6 problemas bem comportados, e `f` concorda em ≥ 1e-13. O BQPGAUSS deu 89 na CPU e 102 na GPU, por arredondamento (no AMD a GPU deu 118). Tabelas em `resultados/table_*_fase6_pre_nvidia.txt`.
  - **Fase 6 validada nos dois backends.**

### 2026-11-26 — instrumentação da medição (`GENCAN_TIMING`; `docs/MEDICAO.md`, passo 1)
- **Arquivo/rotina:** `sources/gencan.f90` (`genuncb`, `gencanb`), `sources/lssit.f90` (módulo, `lssitini`, rotinas `tm_*` novas), `sources/lssit_gpu.f90` (`lssit_gpu_init`, `setup_spmv`), `sources/cutestma.f90`, `CMakeLists.txt`, `CMakePresets.json`.
- **O que mudou (em relação a `gencan-cg-standalone/`):**
  - **`gencan.f90`:** primeira mudança desde a fase 6. Sob `#ifdef GENCAN_TIMING`, três chamadas de uma linha em volta de `preparehv` e `cgm`, em `genuncb` e em `gencanb`. Sem a macro, o arquivo é o original.
  - **`lssit.f90`:** sob `#ifdef GENCAN_TIMING`, acumuladores de módulo (`tm_*`), a zeragem no `lssitini` e as rotinas `tm_marca`, `tm_acum_prep` e `tm_acum_cg`.
  - **`lssit_gpu.f90`:** registra sempre `t_init` (inclui a criação do contexto), `mem_alloc`, `buf_max` e `mem_dev` (`hipMemGetInfo`).
  - **`cutestma.f90`:** deixa de ser idêntico ao da referência, por decisão do usuário em 26/11/2026.
    - Sempre mede o tempo de parede da chamada ao solver e imprime `Wall-clock time in seconds`.
    - Com a macro, escreve `medicao.txt`; o `tabline.txt` não muda.
    - O `cutestma.f90` passou a ser pré-processado.
  - **CMake:**
    - opção `GENCAN_TIMING` (padrão `OFF`) aplicada às bibliotecas e aos `cutestma_*`;
    - presets `amd-medicao` e `nvidia-medicao`;
    - os presets de validação fixam `OFF`.
- **Por quê:** medição justa em tempo de parede, com decomposição (`docs/MEDICAO.md` §3–4). O `cpu_time` não serve para a GPU.
- **Validação (AMD, 26/11/2026):**
  - `compare-cpu-ref.sh` com 0 diferenças: a linha nova de tempo é ignorada como as outras de tempo;
  - testes 6/6 e 9/9;
  - build só CPU com a macro compila e roda;
  - `HIP_PLATFORM=nvidia` em AUTO com a macro: compila só a CPU;
  - `pequena.txt` com `amd-medicao`: contagens e `f` idênticos às tabelas da fase 6 nos dois modos, e `t_cg + t_prep ≤ t_solve` em todos.
  - **[NÃO VERIFICADO]** build `nvidia-medicao`.

### 2026-12-11 — modo não comprimido na GPU: `H v + ρ Jᵀ(J v)` sem montar `JᵀJ`
- **Arquivo/rotina:**
  - `sources/lssit.f90`: `preparehv`, só o bloco `#ifdef GENCAN_GPU`;
  - `sources/lssit_gpu.f90`: tipo, `lssit_gpu_spmv`, `lssit_gpu_free` e as rotinas novas `lssit_gpu_prepare_jac`, `lssit_gpu_nojac`, `jac_init`, `setup_jac` e `teardown_jac`;
  - `sources/cgm_kernels.cpp`: `k_face_scatter` e `k_face_gather_axpy`;
  - `sources/cgm_gpu.f90`: sai o `stop` de `precond` com `m + p > 0`.
- **O que mudou (em relação a `gencan-cg-standalone/`):**
  - O caminho da GPU passa a aceitar o modo não comprimido do `lssit` de referência (`compressed = .false.`, `constrin`, `jsta`/`jlen`/`jvar`/`jval`, `rho`), que antes só existia na CPU (`computetruehv`).
  - O `J` fica na GPU em CSR, com os índices **originais** das variáveis, junto com `Jᵀ`, que é montado por contagem por coluna. A face não compacta o `J`. Em vez disso, `v` (nfr) é espalhado num vetor de tamanho n, com zeros nas variáveis fixas; depois vêm `t = J v` e `w = Jᵀ t`, e por fim `hv(i) += ρ w(ifr(i))`.
  - O padrão de `J`/`Jᵀ` só é refeito quando `jlen` ou `jvar` mudam. Em todo passo, os `jne` valores vão para a GPU, e um kernel (`launch_scatter`) os espalha em `Jᵀ`.
  - O pré-condicionador não muda: o `pdiag` do `comphpre` já inclui `ρ diag(JᵀJ)`.
  - No modo comprimido (o Gencan isolado e o Algencan sem `ALGENCAN_JTJV`), `has_j = .false.` e o comportamento é o anterior.
- **Por quê:** o profiling do HUESTIS com `gprof` mostrou cerca de 70% do tempo em montar `JᵀJ` (`evalhal` + `collapse` + `removenull`). Ver `algencan-cg-gpu/CHANGELOG.md`, 11/12.
- **Validação (AMD, 11/12):**
  - `compare-cpu-ref.sh` com 0 diferenças;
  - `test_cgm_gpu` OK;
  - `algencan_cpujv` contra `algencan_gpujv` nos 13 problemas pequenos da `validacao.txt` e em 12 problemas do regime denso (`algencan-cg-gpu/resultados/validacao-jv.csv`).

### 2026-12-11 — variantes do pré-condicionador no `comphpre` (macros de teste)
- **Arquivo/rotina:** `sources/lssit.f90`, `comphpre`.
- **O que mudou (em relação a `gencan-cg-standalone/`):** dois blocos curtos, ativados só por macros de teste; sem elas o código é o da referência.
  - `LSSIT_PRECOND_SEMDIAG`: o laço que soma ρ·diag(JᵀJ) ao `pdiag` não roda (`pdiag = 0`, como no modo comprimido).
  - `LSSIT_SEM_PRECOND`: o `comphpre` devolve `inform = 1` logo no início, e o Gencan chama o `cgm` sem pré-condicionador.

  São as únicas macros neste arquivo que não são `GENCAN_GPU`/`GENCAN_TIMING`, uma exceção pedida pelo usuário para a comparação com o orientador.
- **Por quê:** no Algencan-CG (modo não comprimido), o termo ρ·diag(JᵀJ) explica regressões (EG3, LUKVLI5, LCH). Na reunião de 11/12 ficou decidido testar sem aceleração e comparar os pré-condicionadores. Ver `docs/orientador/PRECOND.md`.
- **Validação:** `compare-cpu-ref.sh` com 0 diferenças; `run-tests.sh` 9/9. As variantes reproduzem o controle feito com cópias dos fontes (AUG3DQP).
