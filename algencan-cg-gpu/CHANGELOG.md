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

O tempo local é o de parede, nesta máquina. O da tabela é tempo de CPU, medido em outra máquina.
