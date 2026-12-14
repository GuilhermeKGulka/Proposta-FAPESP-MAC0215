# Algencan-GPU: o Algencan 4.0.0 com o Gencan-CG em GPU

Este documento descreve a implementação como ela está: o algoritmo, o que roda na CPU e na GPU, as estruturas de dados, cada rotina e cada kernel, o custo e como compilar e rodar. O histórico das mudanças está em `algencan-cg-gpu/CHANGELOG.md` e `docs/CHANGELOG_GPU.md`.

Marcações: **[estimativa]** é conta a partir de especificações, não medida; **[NÃO VERIFICADO]** é afirmação ainda não conferida; **[ABERTO]** depende de decisão.

---

## 1. Visão geral

O Algencan-GPU é o Algencan 4.0.0 com uma única troca: o subproblema de cada iteração externa é resolvido pelo **Gencan com gradiente conjugado** (Gencan-CG) em vez do Gencan com fatoração MA57. O CG roda inteiro na GPU. O resto (laço externo, aceleração Newton-KKT, fase de viabilidade, avaliações do problema) é o do Algencan original e roda na CPU.

O mesmo código gera dois executáveis:

| Alvo | CG | Uso |
|---|---|---|
| `algencan_gpu` | na GPU (HIP: ROCm ou CUDA) | a versão principal |
| `algencan_cpu` | na CPU (o `cgm` de referência) | comparação e máquinas sem GPU |
| `algencan_ma57` | — | o Algencan 4.0.0 original, para referência |

A diferença entre `algencan_cpu` e `algencan_gpu` é só a macro `GENCAN_GPU`, que liga três desvios curtos nos fontes do Gencan (§5). Os dois executam o mesmo algoritmo.

---

## 2. O algoritmo

### 2.1 Lagrangiano aumentado

O Algencan resolve

  min f(x)  sujeito a  h(x) = 0,  g(x) ≤ 0,  ℓ ≤ x ≤ u,

com h: ℝⁿ → ℝᵐ e g: ℝⁿ → ℝᵖ. A cada iteração externa k, com multiplicadores λ ∈ ℝᵐ, μ ∈ ℝᵖ₊ e penalidade ρ > 0, ele minimiza aproximadamente, nas caixas, o Lagrangiano aumentado

  L_ρ(x) = f(x) + (ρ/2) [ Σᵢ (hᵢ(x) + λᵢ/ρ)² + Σⱼ max(0, gⱼ(x) + μⱼ/ρ)² ].

Depois atualiza os multiplicadores (λ ← λ + ρh, μ ← max(0, μ + ρg), com salvaguardas) e aumenta ρ se a inviabilidade não caiu o bastante.

Com λ̄ = λ + ρh(x) e μ̄ = max(0, μ + ρg(x)), as derivadas são

  ∇L_ρ(x) = ∇f(x) + J(x)ᵀ(λ̄, μ̄),
  ∇²L_ρ(x) = H_L(x) + ρ JₐᵀJₐ,  com  H_L = ∇²f + Σ λ̄ᵢ ∇²hᵢ + Σ μ̄ⱼ ∇²gⱼ.

Aqui Jₐ são as linhas do Jacobiano das igualdades e das desigualdades ativas (μ̄ⱼ > 0). Fora do conjunto em que alguma desigualdade troca de estado, ∇²L_ρ existe e é essa matriz. Daqui em diante, J = Jₐ.

### 2.2 Aceleração Newton-KKT

No início de cada iteração externa, o Algencan tenta até 10 passos de Newton no sistema KKT do problema original, a partir do ponto e dos multiplicadores correntes. Cada passo fatora a matriz KKT com a MA57 (`newtkkt.f90` e `lss.f90` do Algencan 4.0.0, sem mudança). Se encontra um ponto KKT dentro das tolerâncias, o Algencan para (`istop 1`). Senão, guarda o melhor ponto e segue para o subproblema.

### 2.3 Gencan (subproblema)

O Gencan minimiza L_ρ nas caixas por restrições ativas. A cada iteração ele decide entre ficar na face corrente (o conjunto de variáveis livres F, as que não estão presas a uma cota) ou sair dela. Para sair, usa um passo de gradiente espectral projetado. Para ficar, dá um **passo de Newton truncado** em F:

  [∇²L_ρ(x)]_FF · d = −[∇L_ρ(x)]_F,

seguido de busca linear com extrapolação. O sistema é resolvido aproximadamente pelo **CG pré-condicionado**, com região de confiança ‖d‖∞ ≤ δ e passo máximo dentro da caixa.

### 2.4 Fase de viabilidade

Se o Lagrangiano aumentado termina num ponto inviável, o Algencan minimiza ½‖c(x)‖² nas caixas com o mesmo Gencan (`feasgencan.f90`). Aqui c junta h e as partes positivas de g. A Hessiana é

  Σⱼ cⱼ ∇²cⱼ + JᵀJ,

com a mesma estrutura de §2.1 e ρ = 1. O mesmo produto da §3 serve às duas fases.

---

## 3. O produto Hessiana-vetor sem montar JᵀJ

O CG só usa a Hessiana em produtos v ↦ ∇²L_ρ v. O Algencan-GPU **nunca forma** JᵀJ. O produto é calculado como

  ∇²L_ρ v = H_L v + ρ Jᵀ (J v).

- **Custo por produto:** nnz(H_L) + 2·nnz(J) multiplicações e somas, sem preenchimento. Montar ρJᵀJ custaria Σₐ kₐ(kₐ+1)/2 entradas, em que kₐ é o número de variáveis da restrição a. Uma restrição densa em n variáveis geraria n²/2 entradas.
- **Na CPU:** é o "modo não comprimido" do `lssit` de referência do Gencan (`computetruehv`): Hv = H v + ρ Σⱼ (aⱼᵀv) aⱼ sobre as restrições ativas.
- **Na GPU:** três SpMV em CSR e dois kernels de face (§6.3).

Nas variáveis livres, o produto é

  [∇²L_ρ]_FF v_F = H_FF v_F + ρ · Pᶠ Jᵀ J (Pᶠ)ᵀ v_F,

em que (Pᶠ)ᵀ coloca v_F num vetor de ℝⁿ, com zero nas variáveis fixas, e Pᶠ recolhe as componentes livres. J fica com os índices originais das variáveis e não é compactado pela face.

---

## 4. Onde roda cada parte

| Etapa | Onde | Frequência |
|---|---|---|
| Avaliar f, ∇f, c, J, H_L (CUTEst ou rotinas do usuário) | CPU | a cada avaliação |
| Laço externo, multiplicadores, ρ | CPU | iteração externa |
| Newton-KKT (MA57) | CPU | iteração externa |
| Gencan: face, gradiente espectral projetado, busca linear, extrapolação | CPU | iteração do Gencan |
| Copiar o J ativo para o `lssit` | CPU | iteração do Gencan |
| Pré-condicionador (`comphpre`) | CPU | iteração do Gencan |
| Padrão CSR de H, J, Jᵀ | CPU | só quando a face ou o conjunto ativo mudam |
| Valores de H_L e de J → GPU | PCIe | iteração do Gencan |
| **CG inteiro**: produtos, atualizações, reduções, testes | **GPU** (testes no host, 1 leitura por iteração) | iteração do CG |

O CG é a única parte repetida centenas a milhares de vezes por iteração do Gencan. Ele trabalha só com vetores de tamanho nfr e com as matrizes já na GPU.

---

## 5. Organização do código

```
algencan-cg-gpu/
  sources/algencan.f90      Algencan 4.0.0 (laco externo, evalal/evalnal/evalhal)
  sources/feasgencan.f90    fase de viabilidade (evalsqf/evalnsqf/evalhsqf)
  sources/memev.f90         avaliacoes com memoria e escala (do 4.0.0)
  cutest/algencanma.f90     driver CUTEst (do 4.0.0)
  ../algencan-4.0.0/.../lss.f90, newtkkt.f90   Newton-KKT com MA57, sem copia
gencan-cg-standalone-gpu/sources/
  gencan.f90                Gencan (igual a referencia)
  lssit.f90                 Hessiana do subproblema, produto, pre-condicionador
  cgm.f90                   CG de referencia (CPU)
  lssit_gpu.f90             estado da GPU: H, J, J^T, vetores, SpMV       [GENCAN_GPU]
  cgm_gpu.f90               CG na GPU                                      [GENCAN_GPU]
  cgm_kernels.cpp           kernels HIP                                    [GENCAN_GPU]
  hipsparse_generic.f90     bindings da API generica do hipSPARSE          [GENCAN_GPU]
```

Os três pontos em que o build GPU se desvia do Gencan de referência, sempre sob `#ifdef GENCAN_GPU`:
1. `lssit_type` ganha `usegpu` (padrão `.true.`) e `gpu` (`lssit_gpu_type`).
2. `preparehv`: com `usegpu` e `truehp`, prepara a Hessiana na GPU (§6.2) no lugar da compactação da CPU.
3. `cgm`: se `lssit%gpu%active`, chama `cgm_gpu` (mesma assinatura) e retorna.

---

## 6. Rotinas, uma a uma

Para cada rotina: **M** é o que ela calcula, **C** o custo e as estruturas, **H** onde roda e o que a limita.

### 6.1 Lado do Algencan (CPU)

#### `algencan` (`algencan.f90`)
- **M:** prepara e chama o laço externo e, se preciso, a fase de viabilidade.
- **C:** cria uma vez, para a execução inteira:
  - o `lss` (MA57) do Newton-KKT, com capacidade `huge` (a memória só é tocada até o nnz da matriz KKT, como no original);
  - o `lssit` do Gencan-CG: `lssitini(evalnal, truehp=.true., hlnnzmax, jnnzmax, n, m, p)`.
- **H:** a primeira preparação na GPU cria o contexto do dispositivo (~0,1–0,2 s, uma vez por execução). O mesmo `lssit` e a mesma memória da GPU servem a todas as iterações externas e à fase de viabilidade.

#### `evalhal` (`algencan.f90`)
- **M:** calcula λ̄, μ̄ e o conjunto ativo (`workl`: igualdades sempre, desigualdades com μ̄ > 0), avalia H_L(x, λ̄, μ̄) em COO (um triângulo) e o J das restrições ativas.
- **C:**
  - entrega H_L ao Gencan (`halrow`/`halcol`/`halval`);
  - copia o J ativo **escalado** para o `lssit`, linha a linha e sem buracos (`jsta(j+1) = jsta(j) + jlen(j)`; linhas inativas com `jlen = 0`), além de `constrin`, `rho` e `compressed = .false.`;
  - custo da cópia: O(nnz J).
- **H:** CPU, um núcleo. O custo dominante é a avaliação de H_L e J pelo problema.

#### `evalhsqf` (`feasgencan.f90`)
- **M:** o mesmo para ½‖c‖²: Σ cⱼ∇²cⱼ em COO, e o J **não escalado** no `lssit`, com ρ = 1.
- **C/H:** como o `evalhal`.

#### Driver (`algencanma.f90`)
- `hlnnzmax = nnz(H_L)` (`cutest_cdimsh`): é a capacidade do `lssit` e da memória da GPU para H.
- `jnnzmax = 2·nnz(J)` (as restrições de dois lados viram duas).
- Mede o tempo de parede da chamada ao `algencan` e, com `GENCAN_TIMING`, escreve `medicao.txt`.

### 6.2 `lssit` (CPU, código de referência do Gencan)

#### `comphpre` e `applyhpre`: pré-condicionador
- **M:** P = D + Q, em que:
  - D = σI + ρ·diag(JᵀJ), com σ o coeficiente espectral (`plspg`) calculado do último par (s, y) e limitado;
  - Q é a correção BFGS de D com esse par, aplicada quando a face não mudou.

  O CG usa z = P⁻¹r = r/D + c₁ u + c₂ s, com u = s − D⁻¹y e c₁, c₂ escalares que dependem de sᵀr e uᵀr.
- **C:** O(n + nnz J) por iteração do Gencan, na CPU. D, s e u vão para a GPU no início de cada CG.

#### `preparehv`
- **M:** prepara o produto na face F.
- **C:** no build GPU, chama `lssit_gpu_prepare` (H_L) e `lssit_gpu_prepare_jac` (J), §6.3. No build CPU, compacta H pela face, e o J é usado diretamente pelo `computetruehv`.

#### `computetruehv` (build CPU)
- **M:** Hv = H_FF v + ρ Σⱼ (aⱼᵀ ṽ) aⱼ, restrito a F.
- **C:** O(nnz H_FF + 2 nnz J) por produto, um núcleo.

### 6.3 `lssit_gpu.f90`: as matrizes na GPU

Toda a memória da GPU é alocada **uma vez**, com as capacidades máximas (`hnnzmax`, `jnnzmax`, n, m + p). Os padrões CSR só são refeitos quando mudam. Os valores são enviados a cada iteração do Gencan.

#### `lssit_gpu_init`
- **C:** aloca no device:
  - o CSR de H (`row_ptr` n+1; `col` e `val` 2·hnnzmax, porque o triângulo é espelhado);
  - os vetores de posição do COO (`pos1`, `pos2`) e os valores do COO (hnnzmax);
  - 11 vetores double e 2 int de tamanho n (os do CG);
  - 7·1024 doubles de reduções parciais, um contador atômico e 15 doubles de resultados.

  Cria o handle do hipSPARSE.
- **H:** memória ≈ 40·hnnzmax + 96·n bytes + ~57 KB.

#### `lssit_gpu_prepare` (H_L)
- **M:** forma H_FF, o bloco de H_L nas variáveis livres renumeradas 1..nfr, como matriz cheia (os dois triângulos).
- **C:**
  1. compara a estrutura do COO e a face com as da chamada anterior (O(hne + n), para na primeira diferença);
  2. se mudaram, chama `build_pattern` e envia `row_ptr`, `col`, `pos1` e `pos2`; refaz o descritor e o buffer do SpMV e chama `SpMV_preprocess` (`setup_spmv`);
  3. sempre envia os hne valores do COO e chama `k_scatter`.
- **H:** 8·hne bytes por iteração do Gencan pelo PCIe (mais 16·hne + 4·nfr quando o padrão muda).

#### `build_pattern` (host)
- **M:** COO (um triângulo, índices originais) → CSR da face (os dois triângulos).
- **C:** renumeração da face, contagem por linha (cada entrada fora da diagonal conta também para a linha do espelho), soma de prefixos, colocação com um cursor por linha. Guarda `pos1(e)` e `pos2(e)`, as posições da entrada e do espelho no CSR. O(n + hne).
- **H:** CPU, sequencial, acesso disperso. Só roda quando o padrão muda.

#### `lssit_gpu_prepare_jac` (J e Jᵀ)
- **M:** guarda J ((m+p) × n, CSR por linha) e Jᵀ (n × (m+p), CSR por linha de Jᵀ = coluna de J), com os índices originais, mais ρ e a lista `ifr` das variáveis livres.
- **C:**
  - o padrão muda quando muda `jlen` (conjunto ativo) ou `jvar` (estrutura). Nesse caso:
    - `jrp` é a soma de prefixos de `jlen`;
    - o CSR de Jᵀ é feito por contagem por coluna com cursor, guardando `jtpos(e)`, a posição da entrada e de J dentro de Jᵀ;
    - envia tudo e refaz descritores e buffers (`setup_jac`). Custo O(n + nnz J);
  - sempre:
    - envia os jne valores, que **já são** o vetor de valores do CSR de J (as linhas são contíguas);
    - espalha-os em Jᵀ com `k_scatter` (sem espelho);
    - recalcula e envia `ifr` (O(n)) e zera `vfull`.
- **Por que J não é compactado pela face:** a troca de face custa só enviar `ifr` (4·nfr bytes). As colunas das variáveis fixas continuam em J, mas multiplicam zeros de `vfull`, e os resultados delas em Jᵀt são ignorados pelo gather.
- **H:** 8·jne + 4·nfr bytes por iteração do Gencan pelo PCIe. Memória ≈ 32·jnnzmax + 20·n + 12·(m+p) bytes.

#### `lssit_gpu_nojac`
Desliga o termo de J (modo comprimido do `lssit`, usado pelo Gencan isolado sem restrições).

#### `lssit_gpu_spmv`: o produto usado pelo CG
- **M:** y = H_FF x; com J: y ← y + ρ Pᶠ Jᵀ J (Pᶠ)ᵀ x.
- **C:** a sequência é:
  1. SpMV(H): y = H_FF x;
  2. `k_face_scatter`: vfull[ifr(i)] = x(i);
  3. SpMV(J): t = J vfull;
  4. SpMV(Jᵀ): w = Jᵀ t;
  5. `k_face_gather_axpy`: y(i) += ρ w[ifr(i)].
- **H:** cinco lançamentos assíncronos na mesma stream, sem sincronização. O SpMV em CSR é limitado por banda: por entrada, lê 8 B de valor, 4 B de coluna e 8 B de x (acesso disperso, muitas vezes no cache), e faz 2 flops. A intensidade aritmética fica em ~0,1–0,17 flop/byte.

### 6.4 `cgm_gpu.f90`: o CG

- **M:** o mesmo CG pré-condicionado do `cgm` de referência, com os mesmos testes na mesma ordem:

| `cginfo` | Teste |
|---|---|
| 0 | convergência: ‖r‖² ≤ ε²‖g‖² |
| 1 | d atinge a fronteira da região de confiança |
| 3 | direção não é de descida, ou é quase ortogonal ao gradiente |
| 4 | o modelo quadrático não progride há 5 iterações |
| 5 | passo limitado pela caixa (`abox ≤ 0,1`) |
| 6 | o passo não muda d numericamente |
| 7 | curvatura não positiva: pᵀHp ≤ 0 |
| 8 | número máximo de iterações |

- **C:**
  - **Início:**
    - envia x, ℓ, u e g compactados pela face (4 vetores double) e os indicadores das cotas (2 vetores int);
    - com pré-condicionador, envia também D, s e u;
    - faz r = g e d = 0 no device.
  - **Iteração:** todos os escalares que o host precisa (pᵀHp, pᵀd, gᵀp, pᵀr, ‖p‖², os passos até a região de confiança, ‖r‖², rᵀD⁻¹r, sᵀr, uᵀr, `abox`, quantas componentes de d mudaram) são calculados por reduções na GPU e lidos **numa só cópia de 15 doubles**.
  - **Execução especulativa:** decidido o passo α da iteração k, o host lança, sem esperar:
    - `k_update` (d e r da iteração k);
    - para k+1: `k_update_p_dev` (nova direção), o produto (§6.3) e `k_dots1` (reduções da nova direção).

    Só então lê os 15 escalares. Se um teste de parada da iteração k disparar, o trabalho de k+1 é descartado: ele só escreveu em p e Hp, e d e r já estão certos.
  - **Fim:** d volta ao host (nfr doubles).
- **H:**
  - uma iteração do CG tem 8 lançamentos (`k_update`, `k_update_p_dev`, 3 SpMV, 2 kernels de face e `k_dots1`) e **uma** sincronização (cópia device→host de 120 bytes);
  - o custo fixo medido nesta máquina é **~50 µs por iteração**, quase independente de n: latência de lançamento, sincronização e reduções;
  - com nnz(H_L) + 2 nnz(J) pequeno, o CG na CPU é mais rápido. A GPU ganha quando o trabalho por produto passa dessa latência.

### 6.5 Kernels (`cgm_kernels.cpp`)

Constantes: blocos de 256 threads (`BS`), até 1024 blocos (`MAXB`), laços com passo de grade.

| Kernel | M (o que calcula) | Acesso à memória por elemento | H (hardware) |
|---|---|---|---|
| `block_reduce<NS,NM>` | NS somas e NM mínimos de um bloco | memória compartilhada: (NS+NM)·256 doubles | árvore com log₂ 256 = 8 passos e `__syncthreads`; até 14 KB de LDS por bloco |
| `grid_finish<NS,NM>` | reduz os parciais de todos os blocos **no mesmo lançamento** | cada bloco escreve NS+NM doubles; o último lê todos | `__threadfence` + `atomicInc` num contador: o bloco que termina por último faz a soma final, em ordem fixa de bloco. O contador volta a zero sozinho |
| `k_dots0` | rᵀD⁻¹r, sᵀr, uᵀr (início do CG pré-condicionado) | lê r, D, s, u (32 B) | limitado por banda |
| `k_update_p_dev` | z = r/D + c₁u + c₂s (ou z = r); p ← −z + βp, com β = sgn·(zᵀr)/(zᵀr)ₖ₋₁ | lê r, D, u, s, p; escreve p (48 B) | c₁, c₂ e zᵀr são calculados **no device** a partir das reduções anteriores, então o host não espera por elas |
| `k_dots1` | pᵀHp, pᵀd, gᵀp, pᵀr, ‖p‖² e os passos até ±δ para +p e −p | lê p, Hp, d, g, r (40 B) | 5 somas e 2 mínimos numa passada |
| `k_update` | d ← d + αp, r ← r + αHp; depois ‖r‖², nº de componentes com \|αpᵢ\| > ε·max(1,\|dᵢ\|), rᵀD⁻¹r, sᵀr, uᵀr e o passo máximo na caixa | lê 12 vetores e escreve 2 (~100 B) | o kernel mais pesado do CG; junta a atualização com as reduções da iteração seguinte |
| `k_scatter` | val[p1(e)] = v(e) e, se p2(e) > 0, val[p2(e)] = v(e) | escrita dispersa | COO → CSR de H (com espelho) e J → Jᵀ. Posições distintas: sem atômicos |
| `k_face_scatter` | vfull[ifr(i)] = v(i) | escrita dispersa (12 B) | (Pᶠ)ᵀv |
| `k_face_gather_axpy` | y(i) ← y(i) + ρ·w[ifr(i)] | leitura dispersa (20 B) | Pᶠ(ρJᵀt) somado a H_FF p |
| SpMV do hipSPARSE (CSR) | y = A x | ~12 B por entrada + x | rocSPARSE no AMD, cuSPARSE na NVIDIA |

**Hardware, em geral:**
- Tudo no CG é de baixa intensidade aritmética: produtos internos, `axpy` e SpMV. O limite é a banda de memória e, para vetores pequenos, a latência.
- **[estimativa]** A RX 9070 XT tem ~640 GB/s de banda GDDR6 e 64 MB de Infinity Cache. Um SpMV com 10⁶ entradas leva ~20 µs, da ordem da latência fixa por iteração.
- A precisão é dupla em tudo. A taxa de FP64 do RDNA4 é baixa em relação à de FP32 **[NÃO VERIFICADO]**, mas não limita, porque o gargalo é memória e latência.
- **Determinismo:** os kernels próprios somam em ordem fixa. O SpMV da biblioteca usa o algoritmo padrão. Com J presente, o CG na GPU pode variar de uma execução para outra **[ABERTO]**. A hipótese é atomicidade no SpMV de linhas longas **[NÃO VERIFICADO]**.

---

## 7. Custo

**Por iteração do CG:**

| | Operações | Bytes lidos (aprox.) |
|---|---|---|
| Produto | nnz(H_FF) + 2 nnz(J) multiplicações e somas | 12·(nnz H_FF + 2 nnz J) + vetores |
| Vetores (`update`, `update_p`, `dots1`, face) | O(nfr) e O(n) | ~200·nfr + 8·n |
| Sincronização | 1 cópia de 120 B | — |

**Por iteração do Gencan:**

| | Onde | Custo |
|---|---|---|
| Avaliações (f, ∇f, c, J, H_L) | CPU | depende do problema |
| Cópia do J ativo | CPU | O(nnz J) |
| Pré-condicionador | CPU | O(n + nnz J) |
| Valores de H_L e J → GPU | PCIe | 8·(hne + jne) bytes |
| Padrões (só quando mudam) | CPU + PCIe | O(n + hne + nnz J) |

**Memória da GPU:** ≈ 40·nnz(H_L) + 32·nnz_max(J) + ~120·n + 12·(m+p) bytes, alocada uma vez por execução.

**Quando a GPU compensa:** quando o trabalho por produto (∝ nnz(H_L) + 2 nnz(J)) supera a latência fixa de ~50 µs por iteração do CG. Isso acontece aproximadamente a partir de 10⁵–10⁶ entradas **[estimativa]**. Abaixo disso, `algencan_cpu` é mais rápido. A escolha automática entre CPU e GPU por tamanho está **[ABERTO]**.

---

## 8. Compilar e rodar

Requisitos:
- gfortran;
- CMake ≥ 3.21;
- CUTEst e SIFDecode (`source env_cutest.sh` na raiz);
- a HSL (MA57) compilada em `algencan-4.0.0/algencan-4.0.0/sources/hsl/`, e uma BLAS, que a MA57 usa. As duas só são obrigatórias com a aceleração Newton-KKT (`ALGENCAN_ACEL=ON`, o padrão). Com `-DALGENCAN_ACEL=OFF`, nem `lss.f90`/`newtkkt.f90` nem a HSL e a BLAS são compilados ou ligados (desde 14/12/2026);
- para a GPU, ROCm ou CUDA com hipfort.

```bash
cd algencan-cg-gpu
source ../env_cutest.sh
cmake --preset amd -DPROBLEM=HS10 -DKERNEL_FLAGS="--offload-arch=gfx1201"
cmake --build --preset amd
ulimit -s unlimited
(cd build/amd && ./algencan_cpu && ./algencan_gpu)
```

- O problema CUTEst é fixado na configuração (`-DPROBLEM=NOME[:PARAM=valor,...]`). Para trocar de problema, é preciso reconfigurar.
- Presets:
  - `amd`, `nvidia`, `cpu`: validação;
  - `amd-medicao`, `nvidia-medicao`: liga `GENCAN_TIMING`, e cada execução escreve `medicao.txt`.
- **Medição em lote:**

  ```bash
  PRESET=amd MAQUINA=<nome> MODOS="gpu cpu" LIMITE=120 ./run-medicao.sh <lista>.txt
  ```

  O script recompila por problema, então não edite fontes durante uma rodada. A saída vai para `resultados/<MAQUINA>.csv`. Quando a rodada termina, `./fecha_rodada.sh <MAQUINA> <pasta>` a arquiva em `resultados/rodadas/` e regenera as análises (`tabela_mestra.py`, `analise.py`).
- **Validação:**
  - `gencan-cg-standalone-gpu/compare-cpu-ref.sh`: o build CPU do Gencan tem que ser idêntico à referência;
  - `run-tests.sh`: CG na GPU contra o CG na CPU, em cenários sintéticos;
  - `algencan_cpu` contra `algencan_gpu` nos mesmos problemas.
