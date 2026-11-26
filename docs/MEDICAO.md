# Medição justa de desempenho CPU × GPU (mês 5)

> Status: **aprovado em 26/11/2026**. Passo 1 (instrumentação) feito; o andamento está no §8.
> Base: PLANO §7.2 e §11, proposta FAPESP §6.1 e §6.3, e o código da fase 6 (`main`).

## 1. Objetivo e escopo

Os primeiros experimentos de desempenho do cronograma (mês 5): montar uma medição que compare CPU e GPU de forma justa e tirar um primeiro retrato. Os resultados também orientam as otimizações do PLANO §7.3.

O estudo completo (porte, esparsidade, AMD × NVIDIA, profiling sistemático) fica para os meses 8–10. Esta etapa deixa a instrumentação e os scripts prontos para ele.

## 2. Decisões (26/11/2026)

| | Decisão |
|---|---|
| Instrumentação | (a) contadores sob a macro `GENCAN_TIMING`, em blocos curtos; profilers só em 2–3 problemas representativos |
| `cutestma.f90` | pode mudar para registrar o tempo de parede e as colunas novas. Deixa de ser idêntico ao da referência, e a mudança entra no changelog |
| Problemas | conjuntos A, B e C (§6) |
| Máquina | primeiro o NVIDIA (RTX 5070 Ti), rodado pelo usuário; o AMD depois |

### 2.1 Ajustes em relação à proposta (decididos com o usuário; comunicar ao orientador)

1. **Tolerância de validação: 1e-8, não 1e-6.**
   - O Gencan já para com `gpsupn ≤ eps = 1e-8` (`cutestma.f90`). Validar a concordância CPU × GPU com folga maior que a precisão pedida ao solver não faz sentido.
   - Critério adotado, para execuções que convergiram (`istop = 0`) nos dois modos:
     - `|f_GPU − f_CPU| ≤ 1e-8 · max(1, |f_CPU|)`;
     - `gpsupn ≤ 1e-8` nos dois;
     - mesmo `iter`, exceto nos casos sensíveis a arredondamento confirmados pelo controle de somas invertidas (PLANO §8.10).
   - Execuções que não convergem (ex.: WALL50, `istop = 8`) são reportadas à parte, sem esse critério.
2. **O desempenho é comparado pelo `nnz` da Hessiana, não pelo `n`.**
   - O custo do CG é dominado pelo SpMV, e os benchmarks mostraram que o speedup acompanha o número de não nulos, não o de variáveis.
   - O critério "speedup > 1 para n ≥ 1e5" da proposta passa a ser lido em termos de `nnz`. O limiar exato sai desta medição.
   - **Definição de `nnz`:** número de entradas da Hessiana **cheia** (diagonal mais as duas metades), contado a partir do COO do `evalh` (`hne`, com cada entrada fora da diagonal valendo duas). É fixo por problema e igual nos dois modos.
   - Nos problemas com caixa, o SpMV usa só a face. Por isso também se registra o `nnz` médio da face ao longo das chamadas do `preparehv`. As tabelas e gráficos usam o `nnz` da Hessiana como eixo, e o da face aparece como informação adicional.
   - O `n` continua nas tabelas.

## 3. Métricas

Todas em **tempo de parede** (`system_clock`, contador de 64 bits), por execução:

| Métrica | Definição | Onde é medida |
|---|---|---|
| `t_solve` | tempo da chamada a `genunc`/`gencan`: o "tempo até a convergência" da proposta | `cutestma` |
| `t_init` | criação do contexto e alocações da GPU (`lssit_gpu_init`), reportado **à parte** e também incluído no `t_solve` | `lssit_gpu` |
| `t_cg`, `it_cg` | soma dos tempos e das iterações de todas as chamadas ao `cgm`, nos dois caminhos | `cgm` |
| `t_cg / it_cg` | tempo médio por iteração do CG, incluindo as transferências (compactação e envio de `x`, `g` e limites, e cópia de `d`) | derivado |
| `t_prep` | soma dos tempos do `preparehv` (compactação na CPU; na GPU, montagem do padrão + envio + scatter) | `preparehv` |
| `t_resto` | `t_solve − t_cg − t_prep`: avaliações do CUTEst, `comphpre`, busca linear, projeções | derivado |
| `nnz`, `nnz_face` | §2.1 | `preparehv` |
| `mem_gpu` | memória alocada pelo Gencan na GPU, mais o buffer do hipSPARSE; conferida com `hipMemGetInfo` | `lssit_gpu` |
| `t_total` | o processo inteiro, visto pelo script (conferência) | script |

- O speedup `T_CPU/T_GPU` é reportado de duas formas: com `t_solve` (honesto para quem chama o Gencan uma vez) e com `t_solve − t_init` (o caso do Algencan, em que o contexto seria reaproveitado entre subproblemas).
- A memória da GPU é alocada uma vez e não varia durante a execução, então a "média" pedida pela proposta é igual ao pico. Isso será dito no relatório.

## 4. Instrumentação

- **Macro `GENCAN_TIMING`**, independente de `GENCAN_GPU`, ligada por uma opção do CMake (`-DGENCAN_TIMING=ON`) nos dois executáveis.
  - Sem a macro, os fontes ficam como hoje, e o `compare-cpu-ref.sh` continua exigindo 0 diferenças.
  - O custo dos cronômetros (duas leituras de relógio por chamada do `cgm` e do `preparehv`) é desprezível, mas o build de medição e o de validação ficam separados assim mesmo.
- **Pontos instrumentados** (como foi implementado em 26/11/2026):
  - **`gencan.f90`, nos dois lugares em que aparece a sequência `preparehv` → `cgm`** (`genuncb` e `gencanb`). São três chamadas de uma linha, cada uma sob `#ifdef GENCAN_TIMING`:
    - `tm_marca(lssit)` antes do `preparehv`;
    - `tm_acum_prep(lssit)` entre o `preparehv` e o `cgm`;
    - `tm_acum_cg(cgiter)` depois do `cgm`.
  - O cronômetro ficou no ponto de chamada, e não dentro do `cgm`, porque o `cgm` tem nove `return` (seria um bloco em cada). Medido assim, o tempo do `cgm` pega os dois caminhos, porque o desvio para o `cgm_gpu` está dentro dele.
  - `lssit.f90`: os acumuladores (variáveis de módulo `tm_*`, zeradas no `lssitini`) e as três rotinas acima.
  - O `nnz` da Hessiana é contado uma vez, na primeira chamada, a partir do COO do `evalh`, antes de marcar o tempo.
  - O `nnz` da face só é registrado no modo GPU (é o `nnz` do CSR montado). Na CPU custaria uma passada extra pelo COO a cada passo.
  - `lssit_gpu.f90` (sempre, sem macro, porque custa só duas leituras de relógio e somas):
    - `t_init`, que inclui a criação do contexto;
    - `mem_alloc`, a soma das alocações do Gencan;
    - `buf_max`, o maior buffer do SpMV;
    - `mem_dev`, o que o `hipMemGetInfo` acusa. Ele é bem maior que `mem_alloc` porque inclui o que o hipSPARSE aloca internamente e o arredondamento das alocações. Na OBSTCLAE deu 159 MB contra 2,6 MB.
  - `t_prep` inclui `t_init`, porque a GPU é inicializada no primeiro `preparehv`. A análise usa `t_prep − t_init`.
- **`cutestma`:**
  - mede `t_solve` com `system_clock` sempre, e imprime a linha `Wall-clock time in seconds`;
  - com a macro, escreve também `medicao.txt` (uma linha, separada por espaços): `pname n nbds istop ierr f gpsupn iter fcnt gcnt hcnt t_solve t_cpu t_init t_prep t_cg it_cg ncg nprep nnzh nnzface_media mem_alloc mem_dev`;
  - o `tabline.txt` e o `cpu_time` continuam iguais.
- **Presets:** `amd-medicao` e `nvidia-medicao` (diretórios `build/<preset>-medicao`). Os presets `amd`, `nvidia` e `cpu` fixam `GENCAN_TIMING=OFF`.
- **Profilers** (`nsys` no NVIDIA, `rocprofv3` no AMD) em ODNAMUR, WALL50 e um grande sem caixa. Servem para separar SpMV, kernels, transferências e sincronizações dentro de `t_cg` e `t_prep`, e decidir o §7.3.

## 5. Protocolo

- **Builds:** `gfortran -O3` igual nos dois modos (o preset da máquina). CPU de referência com **um núcleo**, como o Gencan original; a comparação contra CPU multinúcleo fica fora do escopo e é declarada no relatório.
- **Máquina:** sem outras cargas e, se possível, com o governador de frequência em `performance`. Registrar CPU, GPU, versões do driver/ROCm/CUDA, gfortran e `hipcc`.
- **Repetições:** **uma execução por modo, sem aquecimento** (mudança de 26/11/2026). O plano original era um aquecimento descartado e 5 repetições (3 acima de ~5 min). Isso valeu para o conjunto B e para os 5 primeiros problemas do C, e os dados mostraram que repetir não acrescenta nada:
  - cada execução é um processo novo, sem cache para aquecer, e o `rep 0` ficou dentro da variação das repetições (WALL50 CPU: 485,3 s contra 485,9–487,1 s; ODNAMUR GPU: 90,4 s contra 90,0–91,2 s);
  - o desvio padrão entre repetições ficou abaixo de 3%.

  A análise (`analise_medicao.py`) usa a primeira repetição (`rep 1`), ou o `rep 0` quando ela não existe. O CSV bruto guarda todas as execuções.
- **Limites:** sem `ulimit` de tempo de CPU. Como segurança, um limite de 1 h de tempo de parede por execução.
  - Toda execução que estoura o limite é registrada como "não terminou", com problema, tamanho, modo e o tempo decorrido.
  - Essas execuções entram numa **lista à parte no relatório**, porque são justamente as que mais interessam à GPU (pedido do usuário, 26/11/2026). Se só um dos modos estourar, o speedup é reportado como limite inferior (`> 3600 s / T_GPU`).
- **Configuração do Gencan:** `precond = .true.` (padrão da referência), `eps = 1e-8`.
- **Validação em toda execução:** critério do §2.1, aplicado e marcado na tabela.
- **Script:** um `run-medicao.sh` novo (ou uma opção do `run-cutest-gpu.sh`) que, para cada problema e tamanho, compila uma vez e roda aquecimento + repetições em CPU e GPU. Retomável, com um CSV de saída por máquina.

## 6. Problemas

- **A — sem caixa, Hessiana grande:** os 38 problemas com `nnz ≥ 1e5` no tamanho padrão, segundo o CSV do benchmark de Newton-CG (POWER, FMINSURF, VAREIGVL, EIGEN*, BA-L*, MSQRT*, CURLY*, YATP*…). Os YATP* (até 1,7e8 entradas) entram por último, depois de conferir a memória.
- **B — com caixa:** os 18 do `grandes_bound.txt` (`n ≥ 10000`).
- **C — escalonados:** 4 a 6 problemas de dimensão variável, sem caixa e com caixa, em 3 ou 4 tamanhos, escolhidos para cobrir `nnz` de ~1e5 a ~1e7 ou mais. É a curva de speedup contra `nnz`.
  - Candidatos a conferir nos SIF: POWER, FMINSURF, CURLY20, JNLBRNGA, OBSTCLAE, TORSION1, DEGTRID.
  - **[FEITO 26/11]** Os parâmetros do SIF vão no próprio `PROBLEM`, para não ficarem presos no cache: `-DPROBLEM=POWER:N=100000`, `-DPROBLEM=OBSTCLAE:PX=300,PY=300`.
    - O CMake grava uma cópia do SIF em `build/<preset>/sif/` com o parâmetro fixado, aceitando valores fora da lista do SIF, e decodifica essa cópia.
    - O `-force` do `sifdecoder` não pôde ser usado: ele engole o argumento seguinte, e o arquivo de arquitetura da instalação (`sys/pc64.lnx.gfa`) define `HEAD="HEAD"`, que nesta máquina é um cliente HTTP do Perl.
    - Testado no AMD: POWER `N=100000` → n = 100000, OBSTCLAE `PX=PY=300` → 90000, TORSION1 `Q=150` → 90000, ROSENBR sem parâmetro inalterado.
  - Os tamanhos máximos dependem da memória (GPU de 16 GB) e do tempo. Primeiro faz-se uma rodada única de reconhecimento, depois as repetições.

## 7. Saída e análise

- `gencan-cg-standalone-gpu/resultados/medicao/<maquina>.csv`: uma linha por execução, com problema, tamanho, modo, repetição, métricas, `istop`, `f`, `gpsupn`, `iter`, contagens e a validação.
- `gencan-cg-standalone-gpu/analise_medicao.py` (no `.venv`):
  - tabelas de média e desvio padrão;
  - speedup contra `nnz` (com e sem `t_init`);
  - tempo por iteração do CG contra `nnz`;
  - decomposição de `t_solve` em `t_cg`, `t_prep`, `t_resto` e `t_init`.
- Resumo no PLANO §6 e as decisões do §7.3.

## 8. Passos (cada um com commit e, se mexer em código GPU, entrada no changelog)

1. **[FEITO 26/11, AMD]** **Instrumentação:** `GENCAN_TIMING` no CMake, no `lssit`, no `gencan` (pontos de chamada) e no `lssit_gpu`, e o tempo de parede no `cutestma`.
   - Resultado: `compare-cpu-ref.sh` com 0 diferenças, testes 6/6 e 9/9, e `pequena.txt` com a macro com contagens e `f` idênticos às tabelas da fase 6 e `t_cg + t_prep ≤ t_solve` em todos.
   - Observações:
     - o `t_init` é ~0,1 s no AMD;
     - o total de iterações de CG pode diferir em 1–2 entre CPU e GPU (BDQRTIC 102/100, TORSION1 1028/1029), com as iterações externas e as contagens idênticas: um CG parou uma iteração antes ou depois, por arredondamento no critério de parada.

   Plano original do passo: Validação: `compare-cpu-ref.sh` com a macro desligada (0 diferenças), testes sintéticos, e `pequena.txt` com a macro ligada para conferir que `t_cg + t_prep ≤ t_solve` e que as contagens batem.
2. **Parâmetros do SIF no CMake** (`PROBLEM_PARAMS`) e escolha dos tamanhos do conjunto C, com uma rodada única de reconhecimento.
3. **Script de medição** e **script de análise**, testados na `pequena.txt`.
4. **NVIDIA:** o usuário roda A, B e C. É experimento longo, de algumas horas, rodado por lá.
5. **Profiling** de 2–3 problemas no NVIDIA (`nsys`).
6. **Análise**, registro no PLANO §6, e proposta das otimizações do §7.3 com números.
7. **AMD:** repetir 4 e 5 quando a máquina estiver livre, e comparar os backends.

Enquanto a máquina AMD estiver ocupada, os passos 1–3 são feitos aqui só com compilação e os testes rápidos (segundos de GPU). Se nem isso puder, a validação desses passos vai para o NVIDIA.

## 9. Riscos

- **Memória nos maiores problemas** (YATP*, tamanhos grandes do C): COO, CSR com espelho, `pos1/pos2` e os valores enviados podem passar de 16 GB. Conferir antes, pelo `nnz`, e excluir ou reduzir o tamanho.
- **Tempo:** com 5 repetições, os problemas lentos na CPU (ODNAMUR: 450 s; WALL50: 490 s) custavam ~1 h cada só no lado CPU, e o CURLY20:N=250000 estourou 1 h na CPU já no aquecimento. Por isso passamos a uma execução por modo (§5).
- **Variação de tempo** entre repetições (frequência, temperatura): o desvio padrão mostra o tamanho do problema. Se for grande, aumentar as repetições ou fixar o clock.
- **Problemas que não convergem** em um dos modos: reportar à parte, como o WALL50.
