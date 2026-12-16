# CHANGELOG — Algencan 4.0.0 com o Gencan-CG (CPU e GPU)

**Referência:** `algencan-4.0.0/` fica intocado. Toda entrada compara com ele.

**Fontes do Gencan:** vêm de `gencan-cg-standalone-gpu/sources/` (`gencan.f90`, `lssit.f90`, `cgm.f90`, `lssit_gpu.f90`, `cgm_gpu.f90`, `cgm_kernels.cpp`, `hipsparse_generic.f90`), sem cópia. As diferenças deles em relação ao Gencan de referência estão em `docs/CHANGELOG_GPU.md`.

**Marcação no código:** as mudanças são marcadas com o comentário `algencan-cg-gpu`.

## 2026-12-08 — integração inicial

**`sources/algencan.f90`:**
- **Troca do Gencan:**
  - `bmgencan` + `lss` (Gencan com MA57) deram lugar a `modgencan` + `lssit` (Gencan com CG);
  - um único `lssit` é criado em `algencan` (`lssitini(evalnal, truehp=.true., hlnnzmax, 0, n, 0, 0, ...)`) e passado a `algencanb`, `feasgenuncb` e `feasgencanb`. Com isso, o estado da GPU (contexto, memória) é criado uma vez por execução e reaproveitado em todas as iterações externas;
  - a chamada `gencanb` usa `truehp = .true.` no lugar de `hfixstr` e `precond = .true.`, como no `cutestma` de referência do Gencan.
- **Aceleração Newton-KKT:** ela exige a MA57 (sistema KKT indefinido, com inércia), por isso agora só entra com `-DALGENCAN_NEWTKKT`. Sem a macro, o padrão, o método é o Lagrangiano aumentado puro. No 4.0.0 a aceleração é tentada em toda iteração externa, então **o algoritmo difere do da `table-nlp.txt`**. Ligar a macro ainda exigiria um `lss` com MA57 separado **[NÃO IMPLEMENTADO]**.
- **`evalhal`, forma da Hessiana:**
  - `nmin = huge(1)` força a forma explícita `H_L + ρ JᵀJ` (n × n), em vez da heurística de densidade;
  - se ela não couber em `hlnnzmax` (`avoidhal`), o `evalhal` devolve `ierr = -97`, em vez de montar a matriz aumentada `[H_L Jᵀ; J −I/ρ]`, que só serve à MA57.

**`sources/feasgencan.f90`:**
- as mesmas trocas (`lssit`, `truehp`, `precond`, `nmin`, `ierr = -97` no `evalhsqf`);
- o `evalstp` ganhou o argumento `iter`, que o `stpsub` do `modgencan` exige e que não é usado.

**`sources/memev.f90`:** sem mudanças.

**`cutest/algencanma.f90`** (do `algencanma-forcutest.f90`):
- **`hlnnzmax` finito.** No original é `huge(1)`, o que só funciona porque o Linux não reserva a memória de fato; a GPU aloca tudo de uma vez com essa capacidade. Agora vale `nnz(H_L)` (`cutest_cdimsh`) mais o maior `JᵀJ` possível, `Σ_j len_j (len_j + 1)/2` pela estrutura do Jacobiano (`cutest_csjp`, com as restrições de dois lados contadas duas vezes), limitado a 1,5e8 (~6 GB na GPU).
- **Tempo de parede** da chamada ao `algencan`.
- **`medicao.txt`** sob `GENCAN_TIMING`.

**CMake:**
- presets `cpu`/`amd`/`nvidia`/`*-medicao`, como no `gencan-cg-standalone-gpu`;
- executáveis `algencan_cpu` e `algencan_gpu`, gerados do mesmo driver.

**Validação (AMD, 08/12/2026):**
- **HS10:** `algencan_cpu` e `algencan_gpu` dão `f`, `csupn` e `nlpsupn` idênticos em todos os dígitos e os mesmos contadores (19 iterações externas, 53 internas, `fcnt`/`gcnt`/`ccnt`/`jcnt`/`hcnt` iguais).
- **Contra a MA57:** o `f` coincide com o da `table-nlp.txt` (−1,0000000), que levou 13 iterações externas.
- **GPU:** 53 chamadas ao `preparehv` com 1 padrão montado; o contexto foi criado uma vez.

## 2026-12-08 — scripts de medição e validação em 22 problemas

**Novos:**
- `run-medicao.sh`: uma execução por modo, retomável (`resultados/<MAQUINA>.done`), com `LIMITE` em segundos de parede por execução (0 = sem limite) e `ulimit -s unlimited`;
- `analise.py`: compara CPU com GPU e com a `table-nlp.txt`;
- `lista_tabela.txt`: os 740 problemas da tabela, por tempo crescente da MA57. Os 7 sem SIF local ficam comentados;
- `validacao.txt`: 22 problemas.

**Validação CPU × GPU** (`resultados/validacao_*`, AMD, `LIMITE=600`):

| Resultado | Problemas |
|---|---|
| Contadores idênticos; mesmo status e `f` da tabela MA57 | 12 pequenos, PRIMAL2 e TABLE8 |
| Trajetórias diferentes com o mesmo ponto final (`istop 0`, `f` igual até ~1e-11) | SOSQP2, ORTHRGDS, DTOC1NC |
| Sem convergência nos dois modos (`istop 2`) e diferença acima de 1e-8 | HYDROELM, OPTCTRL6 (a MA57, com Newton-KKT, converge) |
| Timeout de 600 s nos dois modos | LISWET11, LISWET7, BRIDGEND (a MA57 leva 1–3 s) |

**Controle de somas invertidas.** A CPU com os produtos internos do `cgm` somados em ordem reversa (cópia temporária dos fontes, sem commit) também muda de trajetória e chega ao mesmo `f`. Iterações externas e internas:

| Problema | CPU normal | CPU com somas invertidas | GPU |
|---|---|---|---|
| SOSQP2 | 17 / 298 | 20 / 380 | 18 / 333 |
| ORTHRGDS | 14 / 57 | 15 / 56 | 15 / 55 |
| DTOC1NC | 5 / 31 | 5 / 30 | 5 / 28 |

É sensibilidade a arredondamento, não bug.

**Timeouts.** No LISWET11, o ρ chega a 5e8 e cada subproblema esgota as 5000 iterações do Gencan. É o mal-condicionamento de `H_L + ρJᵀJ` para o CG, que vale igualmente para a CPU e a GPU.

## 2026-12-10 — referência MA57 local (`algencan_ma57`)

- **`cutest/algencanma.f90`:** com a macro `ALGENCAN_REF`, o mesmo driver é ligado ao Algencan 4.0.0 original (MA57 + Newton-KKT):
  - `hlnnzmax` volta a `huge(1)`, como no original. A estimativa continua sendo impressa e gravada no `medicao.txt`;
  - os contadores do `lssit` saem zerados no `medicao.txt`, que mantém o mesmo formato.

  Sem a macro, nada muda para `algencan_cpu`/`algencan_gpu`: o HS10 deu a mesma saída de antes.
- **CMake:** o alvo `algencan_ma57` só existe se `ALGENCAN_REF_DIR` (padrão `../algencan-4.0.0/algencan-4.0.0/sources`) tiver a `libalgencan.a` e a `libhsl.a` compiladas (PLANO §7.6). A HSL não vai para o git.
- **`run-medicao.sh`:**
  - novo modo `ma57`;
  - compila só os alvos de `MODOS`;
  - `BUILD=<dir>` permite rodar em paralelo com outra rodada;
  - `OPENBLAS_NUM_THREADS=1`.
- **Validação (AMD):**

| Problema | `f` | Iterações externas | Tempo local MA57 (s) | Tempo na tabela (s) |
|---|---|---|---|---|
| HS10 | igual à `table-nlp.txt` (todos os campos idênticos) | 13 | — | — |
| PRIMAL2 | igual à tabela | 3 | 0,28 | 0,62 |
| TABLE8 | igual à tabela | 3 | 0,05 | 0,29 |
| ORTHRGDS | difere em 1e-10 (outra BLAS) | 10 | 0,40 | 0,73 |

## 2026-12-10/11 — Newton-KKT (`ALGENCAN_NEWTKKT`) e `JᵀJ` sem montar (`ALGENCAN_JTJV`)

- **`ALGENCAN_NEWTKKT` (alvo `algencan_gpunk`):**
  - um `lss` com MA57 em nível de módulo (`lssnw`), usado só no passo Newton-KKT, que chama o `newtkktb` como no original;
  - o subproblema continua no CG;
  - HS10: `f`, `istop` e as iterações externas e internas idênticos ao `algencan_ma57`.
- **`ALGENCAN_JTJV` (alvos `algencan_cpujv`, `algencan_gpujv` e `algencan_gpunkjv`):**
  - o `evalhal` não monta mais `H_L + ρJᵀJ`. Ele devolve só `H_L` e passa ao `lssit` o `J` escalado das restrições ativas, linha a linha e sem buracos, junto com `ρ` e `compressed = .false.`. É o modo não comprimido do `lssit` de referência: `computetruehv` faz `H v + ρ Σ (aⱼᵀv) aⱼ`, e o `comphpre` soma `ρ diag(JᵀJ)` ao pré-condicionador;
  - o `compressed = .false.` vem depois do `compressed = .true.` que o `gencan` faz antes de chamar o `evalh`, então o `gencan.f90` não muda;
  - o `lssit` é iniciado com `jnnzmax`, `m` e `p`. O `aldata` ganha um ponteiro para ele;
  - a fase de viabilidade (`feasgencan.f90`, `evalhsqf`) segue o mesmo caminho: a Hessiana de ½‖c‖² vira `Σ cⱼ ∇²cⱼ` mais o J não escalado no `lssit`, com ρ = 1. O `feas_type` ganha um ponteiro para o `lssit`, que só é usado se o `lssit` tiver o mesmo `m + p`;
  - no driver, `hlnnzmax = nnz(H_L)`;
  - a primeira versão (03:05) ainda montava `JᵀJ` no `evalhsqf`, e 5 problemas abortaram com `ierr = -97` (CONT6-QQ, DITTERT, TRO41X9, A2NNDNIL, NET4). Depois da correção, DITTERT e TRO41X9 terminam com `istop 6`, `ierr 0`. As 5 linhas foram retiradas do `amd-gpunkjv.csv`, e esses problemas foram refeitos.
- **Por quê:** no HUESTIS, o `gprof` (build CPU) mostrou `collapse` 34%, `evalhal` 19% e `removenull` 18%: cerca de 70% do tempo era montar `JᵀJ`. A forma explícita (`nmin = huge`) foi o atalho da integração de 08/12.
- **Efeito colateral:** com `m + p > 0`, o pré-condicionador passa a ter `ρ diag(JᵀJ)`. No modo comprimido o `pdiag` era zero, e o pré-condicionador era só a correção espectral mais a BFGS. Por isso as iterações mudam em relação a `algencan_cpu`/`algencan_gpu`. Exemplos: DEGTRIDL fica mais rápido; OPTCTRL6 piora (34 s → 107 s na CPU).
- **Validação, CPU-jv contra GPU-jv (`resultados/validacao-jv.csv`, sem Newton-KKT):**
  - nos 13 problemas pequenos da `validacao.txt` que rodaram, iterações externas e internas idênticas, exceto PRIMAL2 e HYDROELM, que já divergiam por arredondamento;
  - no regime denso:

| Problema | Externas / internas CPU-jv | Externas / internas GPU-jv | `f` | CPU-jv (s) | GPU-jv (s) | GPU sem jv (s) | Algencan (s) |
|---|---|---|---|---|---|---|---|
| HUESTIS | 22 / 53 | 22 / 53 | 4e-15 rel. | 0,05 | 0,25 | 11,3 | 1,30 |
| HUES-MOD | 22 / 38 | 22 / 38 | 7e-16 rel. | 0,05 | 0,25 | 10,0 | 1,01 |
| GILBERT | 23 / 82 | 23 / 82 | idêntico | 0,08 | 0,31 | 13,0 | 1,41 |
| SOSQP2 | 13 / 222 | 13 / 222 | 1e-14 rel. | 0,29 | 0,57 | 63,4 | 1,04 |
| PORTSQP | 21 / 55 | 21 / 55 | idêntico | 0,81 | 1,00 | `JᵀJ` não cabia | 4,17 |
| JANNSON3 | 5 / 9 | 5 / 8 | 5e-13 rel. | 0,10 | 0,27 | `JᵀJ` não cabia | 0,43 |
| DEGTRIDL | 12 / 46 | 14 / 39 | 6e-9 rel. | 114 | 13,0 | `JᵀJ` não cabia | 0,61 |
| CHARDIS1 | 2 / 11 | 2 / 11 | ~0 nos dois | 7,3 | 7,6 | 10,3 | 1,33 |
| C-RELOAD | 15 / 201 | 14 / 923 | outro ponto (−1,0144 / −1,0188) | 0,21 | 6,6 | 7,3 | 1,38 |
| OPTCTRL6 | 11 / 227 | 11 / 227 | 7e-10 rel. | 107 | 59 | 30,2 | 0,24 |
| ORTHRGDS | 15 / 63 | 15 / 64 | 3e-15 rel. | 7,9 | 4,2 | 0,29 | 0,30 |
| DTOC1NC | 4 / 34 | 4 / 34 | 6e-15 rel. | 0,42 | 0,45 | 0,28 | 0,35 |

  - Todos terminam com `istop 0`.
  - Os tempos de CPU-jv, GPU-jv e GPU sem jv não usam Newton-KKT. O Algencan usa.
  - **[NÃO VERIFICADO]** se as divergências de C-RELOAD, DEGTRIDL e JANNSON3 são arredondamento. Falta o controle de somas invertidas.

O tempo local é o de parede, nesta máquina. O da tabela é tempo de CPU, medido em outra máquina.

## 2026-12-11 — versão única: Newton-KKT sempre e `JᵀJ` nunca montado

As macros `ALGENCAN_NEWTKKT` e `ALGENCAN_JTJV` saíram. O comportamento delas virou o único, e a versão sem aceleração e a que montava `JᵀJ` deixam de existir.

| Arquivo | Mudança em relação ao Algencan 4.0.0 | Por quê |
|---|---|---|
| `sources/algencan.f90` | O `algencan` cria um `lss` (MA57, só para o Newton-KKT, como no original) e um `lssit` (Gencan-CG). Os dois são passados ao `algencanb`. O `evalhal` entrega só `H_L` e copia o J ativo escalado e o ρ para o `lssit`. Saem a escolha entre a Hessiana explícita e a aumentada (`avoidhal`, `nmin`, `jdenmax`, `hdenmax`) e as rotinas `collapse` e `removenull`. | O CG só precisa de produtos `Hv = H_L v + ρ Jᵀ(J v)`. Montar `JᵀJ` custa Σ kₐ² por iteração e pode não caber na memória. |
| `sources/feasgencan.f90` | O mesmo no `evalhsqf`, com ρ = 1 e o J não escalado. Saem `avoidhsqf`, `nmin`, `jdenmax`, `hdenmax`, `collapse` e `removenull`. | Idem, na fase de viabilidade. |
| `cutest/algencanma.f90` | `hlnnzmax = nnz(H_L)`. Sai a estimativa de `nnz(JᵀJ)` (`hlest`, `hlnnzcap`). O `medicao.txt` traz `nnzj` (nnz do Jacobiano) no lugar de `hlest`. | A estimativa só servia à montagem. |
| `CMakeLists.txt` | Só `algencan_cpu`, `algencan_gpu` e `algencan_ma57` (referência). A HSL passa a ser obrigatória: `lss.f90` e `newtkkt.f90` vêm do 4.0.0, sem cópia. | Como no original, o Algencan não existe sem a MA57. |
| `run-medicao.sh`, `analise.py`, `graficos.py`, `tabela_mestra.py` | Coluna `nnzj`. O tamanho do problema nas análises passa a ser `nnzprod = nnz(H_L) + 2 nnz(J)`, as entradas lidas por produto no CG (os CSVs antigos usam `hlest`). | |

**Validação** (`resultados/rodadas/2026-12-11_validacao-limpeza`):
- `compare-cpu-ref.sh`: 0 diferenças. `run-tests.sh`: 9 OK.
- HS10: `cpu`, `gpu` e `ma57` com o mesmo `f`, 13 iterações externas e 47 internas.
- 12 problemas das rodadas `cnj`/`gnj` (até 12 s), contra os resultados arquivados:
  - `algencan_cpu`: 12/12 idênticos (`istop`, iterações externas e internas, `f`);
  - `algencan_gpu`: 8/12 idênticos. A2ESSNDL, A5ESSNDL, A2ENSNDL e A0NSSSSL diferem, mas o mesmo binário também varia de uma execução para outra (A2ESSNDL 4 vezes: 24, 24, 22 e 21 iterações internas). Não é efeito da limpeza.
- **[ABERTO]** O CG na GPU não é determinístico de uma execução para outra no modo não comprimido. Nossos kernels de redução têm ordem fixa. A hipótese é o SpMV do hipSPARSE (`HS_SPMV_ALG_DEFAULT`, sem `preprocess` para J e Jᵀ) usar atômicos em linhas longas **[NÃO VERIFICADO]**. As linhas de Jᵀ desses problemas são longas.
- Build sem a HSL (`-DALGENCAN_REF_DIR=/nao/existe`): o CMake para com "HSL (MA57) nao encontrada em ...".

## 2026-12-11 — contadores de tempo das avaliações e do Newton-KKT (`GENCAN_TIMING`)

Só nos presets `*-medicao`. Sem a macro, o código é o mesmo.

| Arquivo | Mudança |
|---|---|
| `sources/memev.f90` | Variáveis de módulo `tm_teval`, `tm_tnkkt`, `tm_teval_nk` (tempo de parede, s). |
| `sources/algencan.f90` | Zera os contadores no início do `algencan`. Mede cada chamada ao `newtkktb` (`tm_tnkkt`) e o tempo das avaliações feitas dentro dela (`tm_teval_nk`). |
| `cutest/algencanma.f90` | `tev_ini`/`tev_fim` em volta de cada callback (`evalf`, `evalg`, `evalc`, `evalj`, `evalhl`), acumulando `tm_teval`. No `algencan_ma57` só `t_eval` é medido. O `medicao.txt` ganha `t_eval t_nkkt t_eval_nk`. |
| `run-medicao.sh` | Colunas novas no CSV. |

Decomposição do `t_solve`:
- avaliações = `t_eval`;
- Newton-KKT sem avaliações = `t_nkkt − t_eval_nk`;
- CG = `t_cg`;
- preparação da Hessiana = `t_prep`;
- resto (lógica do Gencan, pré-condicionador, cópia do J, laço externo, fase de viabilidade) = `t_solve − t_eval − (t_nkkt − t_eval_nk) − t_cg − t_prep`.

Validação: HS10 com o mesmo resultado nos três alvos e os campos novos coerentes. O build `amd` (sem a macro) compila.

## 2026-12-11 — opções `ALGENCAN_ACEL` e `PRECOND` (comparação dos pré-condicionadores sem aceleração)

Na reunião de 11/12 ficou decidido testar o Algencan-CG sem a aceleração Newton-KKT, na CPU e na GPU. Os padrões continuam os do original: com aceleração e com o pré-condicionador de referência.

| Arquivo | Mudança |
|---|---|
| `CMakeLists.txt` | `-DALGENCAN_ACEL=OFF` define `ALGENCAN_SEM_ACEL`. `-DPRECOND=ref\|semdiag\|nenhum` define `LSSIT_PRECOND_SEMDIAG` ou `LSSIT_SEM_PRECOND`. As duas opções valem para `algencan_cpu`/`algencan_gpu` e ficam no cache do build. |
| `sources/algencan.f90` | O bloco Newton-KKT do `algencanb` (de "Trying Newton-KKT" até o `memevrestore`) fica sob `#ifndef ALGENCAN_SEM_ACEL`. |
| `../gencan-cg-standalone-gpu/sources/lssit.f90` | Variantes no `comphpre` (ver `docs/CHANGELOG_GPU.md`). |
| `run-precond.sh`, `lista_precond.txt`, `compara_precond.py` | Rodada em sequência, sem paralelismo: por problema, as três variantes em GPU e CPU, via `run-medicao.sh` com um build por variante (`build/pc_<v>`). A análise sai em Markdown. |
| `../docs/orientador/` | Patches sobre o Algencan 4.0.0 e o Gencan-CG de referência, `compila.sh` (só CPU, sem CMake) e `PRECOND.md`, com as instruções para o orientador. |

Validação:
- `compare-cpu-ref.sh`: 0 diferenças; `run-tests.sh`: 9/9.
- AUG3DQP com aceleração, iterações internas: `ref` 64 (CPU) e 69 (GPU); `semdiag` e `nenhum` 51 nos dois modos. É o mesmo resultado do controle feito com cópias dos fontes.
- AUG3DQP com `ALGENCAN_ACEL=OFF`: 0 tentativas do Newton-KKT.
- Fontes originais mais os patches de `docs/orientador/`, compilados pelo `compila.sh`: idênticos ao build pelo CMake (AUG3DQP, `ACEL=OFF PRECOND=semdiag`).

## 2026-12-13 — benchmark CPU × GPU (`run-bench.sh`)

Só scripts e listas (o `PRESET` escolhe amd ou nvidia, em 14/12). Nenhum fonte, nem o CMake, nem o `run-medicao.sh` mudaram.
- **`run-bench.sh`:**
  - configura um build por variante (`ACEL`, padrão OFF; `PRECOND`, padrão `semdiag`) em `build/<MAQUINA>`;
  - chama o `run-medicao.sh`, que roda GPU e CPU de cada problema em sequência;
  - recusa começar se houver outra rodada ativa.
- **Listas**, geradas por `resultados/analises/2026-12-13_bench/seleciona_bench.py`:
  - `lista_bench.txt`: 118 problemas com `nnzh ≥ 1e5` na rodada de 08/12, em que `H_L + ρJᵀJ` era montado. Seguem em ordem crescente do tempo da GPU;
  - `lista_bench_extra.txt`: os 61 que estouraram 1800 s naquela rodada;
  - `lista_bench_teste.txt`: 3 problemas de teste;
  - `lista_bench_rep.txt`: 10 problemas para repetir a GPU.
- **`analise_bench.py`** (mesmo diretório): status por modo, speedup por faixa de `2 nnz(H_L) + 2 nnz(J)` e conferência da CPU contra outra rodada. Foi testado sobre a `pc_semdiag` de 11/12. **[NÃO VERIFICADO]**: o `run-bench.sh` ainda não rodou, porque esta máquina não tem GPU nem CUTEst.

## 2026-12-14 — sem HSL nem BLAS quando `ALGENCAN_ACEL=OFF`

**Motivo:** o benchmark roda sem aceleração, numa máquina sem a HSL. A MA57 e a BLAS (que só a MA57 usa; nenhum fonte nosso, do Gencan ou do Algencan chama BLAS) não são executadas nesse modo. Mesmo assim, o código as exigia.

**`sources/algencan.f90`**, só sob `ALGENCAN_SEM_ACEL`:
- saem `use bmnewtkkt`, `use lss`, `lssini` e `lssend`;
- o `lss` vira um inteiro fictício em `algencan` e `algencanb`, e a lista de argumentos não muda.

Sem a macro, o texto compilado é o mesmo de antes.

**`CMakeLists.txt`:**
- **Com `ALGENCAN_ACEL=ON`:** a HSL e a BLAS continuam obrigatórias, com a mesma mensagem e uma dica de `-DALGENCAN_ACEL=OFF`.
- **Com `OFF`:** `lss.f90`/`newtkkt.f90` não entram, e nada da HSL/BLAS é incluído ou ligado (`ACEL_SRCS/INCS/LIBS`).
- **`algencan_ma57`:** passa a exigir também a HSL presente.

**Validação:**
- **Nesta máquina** (sem HSL, BLAS, HIP nem CUTEst):
  - `cmake --preset cpu -DALGENCAN_ACEL=OFF` configura e compila `algencan_cpu_lib`, sem nenhum símbolo da MA57 ou da BLAS pendente (`nm -u`);
  - com `ACEL=ON`, o CMake aborta pela falta da HSL, como antes.
- **[NÃO VERIFICADO]:**
  - a execução: o teste curto na máquina NVIDIA tem que repetir a `pc_semdiag` de 11/12, que foi feita com HSL;
  - o build com `ACEL=ON` na máquina AMD.

## 2026-12-14 — `run-bench.sh` repassa `KERNEL_FLAGS`

O `run-bench.sh` passa `KERNEL_FLAGS` ao CMake na primeira configuração do build. O motivo: na NVIDIA, os nossos kernels iam como PTX, sem arquitetura, e eram compilados na hora (JIT) a cada execução. Com o CUDA 12.9, eles podem ser compilados para a placa com `KERNEL_FLAGS=-arch=sm_120`. Na AMD, sem `--offload-arch`, o `hipcc` já compila para a GPU da máquina. **[NÃO VERIFICADO]**: o `-arch=sm_120` pelo `hipcc` 5.7.

## 2026-12-14 — registro da carga da máquina durante a rodada

A máquina NVIDIA é compartilhada. Em 14/12, um usuário ocupava ~8 núcleos, e um processo do root ocupava 13,6 dos 16 GB da GPU, de forma permanente. Para marcar na análise os problemas afetados:
- **`monitora_carga.sh` (novo):** a cada 10 s grava em `resultados/<MAQUINA>_carga.csv` o load average, a CPU ocupada, o uso e a memória da GPU, a memória da GPU de processos que não são nossos e os processos de outros usuários com mais de 50% de CPU.
- **`run-bench.sh`:** liga o monitor durante a rodada (`MONITOR=0` desliga).
- **`run-medicao.sh`:** grava o início e o fim (epoch) de cada execução em `resultados/<MAQUINA>_tempos.csv`. O CSV principal não muda.
- **`analise_bench.py`:** cruza os dois arquivos. Para cada execução, calcula os núcleos ocupados por outros e a memória da GPU de outros, e marca "disputa". O resultado também vai para `<MAQUINA>_disputa.csv`.

**Validação:**
- o monitor rodou nesta máquina (sem GPU);
- a análise foi testada com dados sintéticos;
- **[NÃO VERIFICADO]** as colunas da GPU com `nvidia-smi`.

## 2026-12-16 — correção do registro de carga

- **`monitora_carga.sh`:** a coluna `outros` saía com campos deslocados quando o nome do processo tinha espaço (`UVM global`, `tmux: server`), porque o `comm` vinha antes do `%cpu`. Agora o `ps` lista `pcpu,user,comm`, e os espaços do nome viram `_`. O `%cpu` do `ps` é a média desde o início do processo, o que agora está dito no cabeçalho.
- **`analise_bench.py`:** os núcleos ocupados por outros passam a ser a CPU ocupada da máquina no intervalo (instantânea) menos 1 (o nosso processo). A soma do `ps` fica só como conferência (`nuc_outros_ps`), e as entradas não numéricas são ignoradas. Assim a rodada de 14/12 pode ser analisada.
