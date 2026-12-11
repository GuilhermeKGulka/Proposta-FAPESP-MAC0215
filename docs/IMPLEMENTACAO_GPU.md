# Algencan com Gencan-CG na GPU: funções e kernels (registro de 11/12/2026)

> **Registro histórico.** Este documento foi escrito durante a passagem para o produto sem montar JᵀJ, quando ainda existiam as macros `ALGENCAN_NEWTKKT` e `ALGENCAN_JTJV` e as variantes `gpunk`/`gpunkjv`. A descrição da implementação atual está em `docs/ALGENCAN_GPU.md`.

Este documento descreve, rotina por rotina, o que roda em cada lugar em três níveis:
- **matemático:** o que a rotina calcula;
- **computacional:** custo, estruturas de dados e ordem das operações;
- **hardware:** onde roda, que transferências e sincronizações faz e o que limita o desempenho.

Vale para o estado de 11/12/2026: alvos `algencan_gpunkjv` e `algencan_cpujv`, macros `GENCAN_GPU`, `ALGENCAN_NEWTKKT` e `ALGENCAN_JTJV`. As mudanças em relação às referências estão em `docs/CHANGELOG_GPU.md` (Gencan) e `algencan-cg-gpu/CHANGELOG.md` (Algencan).

Marcações: **[estimativa]** é conta feita de cabeça a partir de especificações, não medida; **[NÃO VERIFICADO]** é afirmação ainda não conferida.

---

## 1. O problema e onde a GPU entra

O Algencan resolve

  min f(x)  sujeito a  h(x) = 0,  g(x) ≤ 0,  ℓ ≤ x ≤ u

por Lagrangiano aumentado (Lagrangiano aumentado = **LA**). A cada iteração externa k, com multiplicadores λ, μ e penalidade ρ, ele minimiza aproximadamente nas caixas

  L_ρ(x) = f(x) + (ρ/2) [ Σᵢ (hᵢ(x) + λᵢ/ρ)² + Σⱼ max(0, gⱼ(x) + μⱼ/ρ)² ].

Esse subproblema é resolvido pelo **Gencan**, um método de restrições ativas para caixas: ele escolhe a face, isto é, as variáveis livres, e dentro dela dá um passo de Newton truncado. O passo de Newton resolve, nas variáveis livres F,

  ∇²L_ρ(x)_FF · d = −∇L_ρ(x)_F,

e quem resolve esse sistema é o **gradiente conjugado (CG)**. É o único ponto que vai para a GPU.

Derivando L_ρ, com λ̄ = λ + ρh e μ̄ = max(0, μ + ρg):

  ∇L_ρ = ∇f + Jᵀ(λ̄, μ̄),
  ∇²L_ρ = H_L + ρ JₐᵀJₐ,  com H_L = ∇²f + Σ λ̄ᵢ∇²hᵢ + Σ μ̄ⱼ∇²gⱼ.

Aqui Jₐ é o Jacobiano das igualdades e das desigualdades ativas (μ̄ⱼ > 0). Daqui em diante escrevo só J.

Depois de cada subproblema, o Algencan tenta a **aceleração Newton-KKT** (`newtkkt.f90`). Ela resolve o sistema KKT do problema original com a MA57, na CPU, exatamente como na referência. Se o LA não chega a um ponto viável, entra a **fase de viabilidade** (`feasgencan.f90`), que minimiza ½‖c(x)‖² nas caixas com o mesmo Gencan. A Hessiana dessa fase é Σ cⱼ∇²cⱼ + JᵀJ, com a mesma estrutura e ρ = 1.

### Onde roda cada parte

| Etapa | Onde | Por quê |
|---|---|---|
| Avaliar f, ∇f, c, J, H_L (CUTEst) | CPU | O CUTEst é Fortran na CPU, e as funções do problema são código do usuário |
| Laço externo, multiplicadores, ρ | CPU | Escalar e barato |
| Newton-KKT (MA57) | CPU | Igual à referência |
| Gencan: face, busca linear, extrapolação, projeções | CPU | Custo O(n) por iteração, com decisões sequenciais |
| Pré-condicionador (`comphpre`) | CPU | O(n + nnz J), uma vez por iteração do Gencan |
| Montar o padrão CSR (quando muda) | CPU | Contagem sequencial, rara |
| Valores de H_L e J → GPU | transferência | Uma vez por iteração do Gencan |
| **CG inteiro** (produtos, reduções, atualizações) | **GPU** | Centenas a milhões de iterações por execução: é onde está o trabalho repetido |

---

## 2. Duas formas de fazer o produto Hessiana-vetor

O CG só precisa de produtos v ↦ ∇²L_ρ·v.

**Forma montada** (até 10/12, alvos `algencan_gpu`/`algencan_gpunk`):
- O `evalhal` forma explicitamente M = H_L + ρJᵀJ em COO. Para cada restrição ativa com k variáveis, ele gera k(k+1)/2 produtos ρ·Jᵢₐ·Jᵢᵦ. Depois junta as entradas repetidas (`collapse`) e tira os zeros (`removenull`).
- Uma restrição com todas as n variáveis gera n²/2 entradas: no HUESTIS (n = 5000), 25 milhões.
- O CG faz 1 SpMV com M.

**Forma sem montar** (desde 11/12, `ALGENCAN_JTJV`):
- O `evalhal` entrega só H_L. O J ativo, escalado, e o ρ vão para o `lssit`.
- O produto é calculado como

  M v = H_L v + ρ Jᵀ (J v).

- O custo por produto é nnz(H_L) + 2·nnz(J), sem preenchimento. No HUESTIS, cerca de 15 mil entradas em vez de 25 milhões.
- É o "modo não comprimido" que o `lssit` de referência já tinha na CPU (`computetruehv`), mas que nenhum chamador preenchia.

As duas formas representam a mesma matriz. A diferença numérica vem da ordem das somas e de um efeito colateral no pré-condicionador (§4.3).

---

## 3. Fluxo de uma iteração do Gencan

```
CPU  evalal/evalnal  -> L_rho(x), grad L_rho(x)                 (CUTEst: f, g, c, J)
CPU  evalhal         -> H_L em COO  (hrow,hcol,hval);  J ativo -> lssit (jsta,jlen,jvar,jval), rho
CPU  comphpre        -> pdiag = rho diag(J^T J), plspg, correcao BFGS (s, y)
CPU  preparehv
       GPU: lssit_gpu_prepare      (H_L: padrao CSR se mudou; valores -> GPU; scatter)
       GPU: lssit_gpu_prepare_jac  (J, J^T: padrao se mudou; valores -> GPU; scatter em J^T; ifr)
CPU  cgm -> cgm_gpu  (o CG inteiro na GPU; 1 sincronizacao por iteracao do CG)
CPU  busca linear / extrapolacao com o d devolvido
```

---

## 4. Lado do Algencan (CPU)

### 4.1 `evalhal` (`algencan-cg-gpu/sources/algencan.f90`), com `ALGENCAN_JTJV`

- **Matemático:**
  1. calcula λ̄ e μ̄ (`workr`) e o conjunto ativo (`workl`: igualdades sempre; desigualdades com μ̄ > 0);
  2. avalia H_L(x, λ̄) com o `evalhl` do CUTEst (COO, um triângulo);
  3. avalia o J das linhas ativas (`memevalj`).
- **Computacional:**
  - copia o J escalado (`scaledjval`) para o `lssit` com linhas contíguas: jsta(1) = 1, jsta(j+1) = jsta(j) + jlen(j), e linhas inativas com jlen = 0. O custo é O(nnz J);
  - põe `compressed = .false.` (o `gencan` põe `.true.` antes de chamar o `evalh`, e o `evalhal` desfaz) e `rho = ρ`;
  - não há mais `collapse`/`removenull`, que eram O(nnz(JᵀJ)) com vetores auxiliares de tamanho n.
- **Hardware:** CPU, um núcleo. O `gprof` no HUESTIS mostrou cerca de 70% do tempo total na forma montada (`collapse` 34%, `evalhal` 19%, `removenull` 18%). Agora isso cai para uma cópia linear.

### 4.2 `evalhsqf` (`feasgencan.f90`), com `ALGENCAN_JTJV`

- **Matemático:** Hessiana de ½‖c‖²: Σ cⱼ∇²cⱼ (o `evalhl` com os "multiplicadores" c) + JᵀJ.
- **Computacional:** igual ao `evalhal`, com o J **não escalado** (como no laço original) e ρ = 1. Só usa o modo novo se o `lssit` tiver o mesmo m + p. O ponteiro `feas%lssit` só é associado nesse caso.
- **Por quê:** sem isso, a fase de viabilidade ainda montava JᵀJ, e com `hlnnzmax = nnz(H_L)` abortava com `ierr = -97` (5 casos na primeira rodada).

### 4.3 `comphpre` e `applyhpre` (`lssit.f90`, código de referência, CPU)

- **Matemático:** o pré-condicionador é P = D + Q, com:
  - D = σI + ρ·diag(JᵀJ), em que σ = `plspg` é o coeficiente espectral sᵀ(y − ρdiag(JᵀJ)s)/sᵀs, limitado;
  - Q a correção BFGS de D com o par (s, y) da última iteração, quando a face não mudou.

  O CG usa z = P⁻¹r = r/D + c₁·(s − D⁻¹y) + c₂·s, com c₁ e c₂ escalares que dependem de sᵀr e (s − D⁻¹y)ᵀr.
- **Computacional:** O(n + nnz J) por iteração do Gencan.
- **Efeito colateral importante:** na forma montada (`compressed`, m = p = 0 no `lssit`), o termo ρ·diag(JᵀJ) era **zero**, e D = σI. No modo novo ele aparece. Isso muda as iterações do CG: DEGTRIDL melhora, OPTCTRL6 piora (34 s → 107 s na CPU).
- **Hardware:** CPU. Os vetores D, s e u = s − D⁻¹y vão para a GPU no início de cada CG (3 cópias de nfr doubles).

### 4.4 Driver (`cutest/algencanma.f90`)

- Com `ALGENCAN_JTJV`, `hlnnzmax = nnz(H_L)` (`cutest_cdimsh`). Antes era nnz(H_L) + Σ len(len+1)/2, limitado a 1,5e8, o que dava até ~6 GB na GPU.
- A memória da GPU para a Hessiana é alocada uma vez, com essa capacidade (§5.1).

---

## 5. `lssit_gpu.f90`: a matriz na GPU

O estado mora em `lssit%gpu` (`lssit_gpu_type`). Toda a memória é alocada **uma vez** por execução, com a capacidade máxima. Os padrões (estruturas CSR) só são refeitos quando mudam, e os valores são enviados a cada iteração do Gencan.

### 5.1 `lssit_gpu_init(gpu, n, hnnzmax)`

- **Computacional:** aloca no host os vetores do padrão e no device:
  - CSR de H: `row_ptr` (n+1), `col` e `val` (2·hnnzmax, porque o triângulo é espelhado), `hcoo`, `pos1` e `pos2` (hnnzmax);
  - 11 vetores double e 2 int de tamanho n, para o CG;
  - 7·1024 doubles de reduções parciais, um contador atômico e 16 doubles de resultados.

  Cria o handle do hipSPARSE.
- **Hardware:**
  - a primeira chamada à API (`hipMemGetInfo`) cria o contexto da GPU: cerca de 0,1 s, o "piso" de toda execução na GPU;
  - memória: 40·hnnzmax + 4(n+1) + 96n + ~57 KB bytes.

### 5.2 `lssit_gpu_prepare(gpu, n, hnnzmax, frvar, hne, hrow, hcol, hval)`

- **Matemático:** forma H_FF, o bloco das variáveis livres F = {i : frvar(i)}, renumeradas 1..nfr, como matriz cheia (os dois triângulos).
- **Computacional:**
  1. detecta mudança de padrão comparando o COO e a face com os da última vez (O(hne + n), para na primeira diferença);
  2. se mudou, chama `build_pattern`, envia `row_ptr`, `col`, `pos1` e `pos2` e refaz os descritores e o buffer do SpMV (`setup_spmv`);
  3. sempre envia os hne valores do COO (`hcoo`) e chama `k_scatter`, que os põe nas posições pos1/pos2 do CSR.
- **Hardware:**
  - transferências host→device de 8·hne bytes por iteração do Gencan (mais 16·hne + 4·nfr quando o padrão muda);
  - um lançamento de kernel;
  - o `hipMemcpy` síncrono do host espera a cópia, e o scatter é assíncrono.

### 5.3 `build_pattern` (host)

- **Computacional:** é o mesmo procedimento do `coo2csr` do orientador:
  1. renumeração da face;
  2. contagem por linha, contando também o espelho das entradas fora da diagonal;
  3. soma de prefixos para o `row_ptr`;
  4. colocação fora do lugar com um cursor por linha.

  Guarda pos1(e) e pos2(e), as posições da entrada e do seu espelho no CSR. O custo é O(n + hne), sequencial.
- **Hardware:** CPU, um núcleo, acesso disperso a `alen`/`col`. Roda só quando o padrão muda: na troca de face ou quando a estrutura do COO muda.

### 5.4 `setup_spmv` / `teardown_spmv`

- **Computacional:**
  - `hipsparseCreateCsr` (nfr × nfr, índices de 32 bits, base 1) e dois `DnVec` (x = p, y = Hp);
  - `SpMV_bufferSize` e alocação do buffer;
  - `SpMV_preprocess`, que analisa a estrutura e prepara o algoritmo do rocSPARSE.
- **Hardware:** o preprocess custa algumas vezes um SpMV, e se paga quando o padrão é reutilizado em muitos produtos (todas as iterações do CG até a próxima troca de face). O algoritmo interno do rocSPARSE após o preprocess não foi conferido. **[NÃO VERIFICADO]**

### 5.5 `lssit_gpu_prepare_jac(gpu, n, mp, jnnzmax, frvar, jsta, jlen, jvar, jval, rho)`, novo em 11/12

- **Matemático:** guarda J ((m+p) × n) e Jᵀ (n × (m+p)) com os índices **originais** das variáveis, além de ρ e da lista ifr das variáveis livres. A face não compacta J. O produto restrito à face fica

  (ρ Jᵀ J v_F)_F = ρ · Pᶠ Jᵀ J (Pᶠ)ᵀ v_F,

  em que (Pᶠ)ᵀ espalha v_F num vetor de tamanho n, com zero nas fixas (`k_face_scatter`), e Pᶠ recolhe as componentes livres (`k_face_gather_axpy`).
- **Computacional:**
  - o padrão muda quando muda jlen (o conjunto ativo) ou jvar (a estrutura). Nesse caso, monta `jrp` (prefixo de jlen) e o CSR de Jᵀ por contagem por coluna, com cursor, guardando jtpos(e), a posição da entrada e de J dentro de Jᵀ. Envia tudo e refaz os descritores (`setup_jac`). Custo O(n + nnz J);
  - sempre:
    - envia os jne valores, que já são exatamente o vetor de valores do CSR de J, porque as linhas são contíguas;
    - espalha esses valores em Jᵀ com `k_scatter` (pos2 = vetor de zeros);
    - recalcula ifr (O(n)) e o envia;
    - zera `vfull`.
  - **Por que não compactar J pela face, nem na CPU nem na GPU:** compactar exigiria renumerar colunas e refazer o CSR a cada troca de face. Com J em índices originais, a troca de face custa só enviar ifr (4·nfr bytes) e zerar `vfull`; as fixas ficam zero para sempre, porque o scatter só escreve nas livres.
- **Hardware:**
  - por iteração do Gencan: 8·jne + 4·nfr bytes host→device e 2 operações curtas no device;
  - memória: 32·jnnzmax + 20n + 8(m+p) + 4(m+p+1) + 4(n+1) bytes.

### 5.6 `setup_jac` / `teardown_jac` / `jac_init` / `lssit_gpu_nojac`

- `setup_jac`: descritores CSR de J e de Jᵀ; `DnVec` de `vfull` (n), `t` (m+p) e `wfull` (n); um buffer para cada SpMV. Não chama o preprocess. **[ABERTO]** Vale chamar, já que o padrão de J muda raramente?
- `jac_init`: alocação única dos vetores do host e do device de J. É chamada na primeira `prepare_jac`, que já tem o contexto criado.
- `lssit_gpu_nojac`: modo comprimido (o Gencan isolado e o Algencan sem a macro). Desliga o termo de J, e o comportamento é o anterior.

### 5.7 `lssit_gpu_spmv(gpu)`: o produto usado pelo CG

- **Matemático:** y = H_FF x, e, se houver J, y ← y + ρ Pᶠ Jᵀ J (Pᶠ)ᵀ x.
- **Computacional:** 1 SpMV (H), ou 1 SpMV + `k_face_scatter` + SpMV(J) + SpMV(Jᵀ) + `k_face_gather_axpy`.
- **Hardware:**
  - todos são lançamentos assíncronos na mesma stream, sem sincronização;
  - o SpMV em CSR é limitado por banda de memória. Por entrada, lê 8 B (valor) + 4 B (coluna) + 8 B de x por acesso disperso (que pode vir do cache), e faz 2 flops. A intensidade aritmética fica em ~0,1–0,17 flop/B;
  - **[estimativa]** com ~640 GB/s de banda da RX 9070 XT, 1e6 entradas levam ≈ 20 µs, o que é comparável à latência fixa de uma iteração do CG (~50 µs, §6). Por isso a GPU só compensa com nnz de ordem 10⁶ ou mais por produto.
  - Com J: os 3 SpMV somam nnz(H_L) + 2·nnz(J) entradas, e há 4 lançamentos a mais por iteração (≈ 5–10 µs cada, **[estimativa]**).

---

## 6. `cgm_gpu.f90`: o CG na GPU

É o mesmo algoritmo do `cgm.f90` de referência: CG pré-condicionado, com região de confiança ‖d‖∞ ≤ δ, passo máximo dentro da caixa e os mesmos testes, na mesma ordem.

Os testes são:
- curvatura não positiva (pᵀHp ≤ 0, `cginfo 7`);
- direção que não é de descida ou é quase ortogonal ao gradiente (`cginfo 3`);
- fronteira da região de confiança (`cginfo 1`);
- caixa (`abox ≤ 0,1`, `cginfo 5`);
- passo sem efeito numérico (`cginfo 6`);
- falta de progresso no modelo quadrático (5 iterações seguidas, `cginfo 4`);
- convergência (‖r‖² ≤ ε²‖g‖², `cginfo 0`);
- número máximo de iterações (`cginfo 8`).

**Computacional:**
- No início:
  - x, ℓ, u, os indicadores das caixas e g da face vão para a GPU (5 vetores double + 2 int);
  - se houver pré-condicionador, também D, s e u;
  - r = g e d = 0.
- Os escalares de que o host precisa (pᵀHp, pᵀd, gᵀp, pᵀr, ‖p‖², os passos máximos, ‖r‖², rᵀD⁻¹r, sᵀr, uᵀr, abox e o número de componentes que mudaram) são calculados por reduções na GPU e lidos **de uma vez**: um único `hipMemcpy` de 15 doubles por iteração.
- **Execução especulativa:** depois de decidir o passo α da iteração k, o host lança em sequência, sem esperar, `k_update` (d e r da iteração k) e, já para k+1, `k_update_p_dev` (nova direção), SpMV e `k_dots1` (reduções da direção nova). Só então sincroniza.
  - Se o teste de parada da iteração k disparar, o trabalho de k+1 é descartado. Ele só escreveu em p e Hp, e d e r já estão certos.
  - Com isso, cada iteração do CG custa **uma** sincronização, em vez de duas ou três.

**Hardware:**
- Por iteração do CG, a sequência é:
  - `k_update`;
  - `k_update_p_dev`;
  - 1 SpMV, ou 3 SpMV + 2 kernels com J;
  - `k_dots1`;
  - um D2H de 120 bytes que bloqueia.
- Medido na rodada de 10/12: **~50 µs por iteração, de n = 90 a n = 6905**. É latência (lançamentos + sincronização + reduções com "último bloco"), e não banda.
- Esse piso explica por que problemas com nnz pequeno e muitas iterações do CG (LAKES: 3 milhões de iterações) são muito mais rápidos na CPU, onde uma iteração com poucos milhares de entradas custa ~1 µs **[estimativa]**.

---

## 7. Kernels (`cgm_kernels.cpp`)

Todos usam blocos de 256 threads (`BS`), até 1024 blocos (`MAXB`) e laços com passo de grade (grid-stride). No RDNA4, um bloco de 256 threads são 8 waves de 32 lanes (wave32, o padrão do HIP no RDNA) **[NÃO VERIFICADO]**.

| Kernel | Matemático | Leitura/escrita por elemento | Observações de hardware |
|---|---|---|---|
| `block_reduce<NS,NM>` | NS somas e NM mínimos de um bloco | memória compartilhada (LDS): (NS+NM)·256 doubles | Árvore em log₂256 = 8 passos com `__syncthreads`. Até 7·256·8 B = 14 KB de LDS por bloco |
| `grid_finish<NS,NM>` | Reduz os parciais de todos os blocos num **único lançamento** | cada bloco escreve NS+NM doubles; o último bloco lê todos | `__threadfence` + `atomicInc` no contador: o bloco que chega por último faz a redução final. Evita um segundo lançamento. O contador volta a zero sozinho (`atomicInc` com teto gridDim−1) |
| `k_dots0` | rᵀD⁻¹r, sᵀr, uᵀr (início do CG pré-condicionado) | lê 4 vetores | Limitado por banda: 32 B por elemento |
| `k_update_p_dev` | z = r/D + c₁u + c₂s (ou z = r); p ← −z + β p, com β = sgn·zᵀr/(zᵀr)₍ₖ₋₁₎ | lê r, D, u, s, p; escreve p | Os escalares (c₁, c₂, zᵀr) são calculados **no device** a partir de `red`, por isso o host não precisa esperar as reduções da iteração anterior |
| `k_dots1` | pᵀHp, pᵀd, gᵀp, pᵀr, ‖p‖², e os passos até a fronteira ±δ da região de confiança para +p e −p (mínimos) | lê p, Hp, d, g, r | 5 somas + 2 mínimos numa passada. Escreve em `red[8..14]` |
| `k_update` | d ← d + αp, r ← r + αHp; depois ‖r‖², quantas componentes mudaram de fato (\|αpᵢ\| > ε·max(1,\|dᵢ\|)), rᵀD⁻¹r, sᵀr, uᵀr e o passo máximo dentro da caixa (`abox`) | lê p, Hp, d, r, x, ℓ, u, indicadores, D, s, u; escreve d, r | O kernel mais pesado do CG: ~100 B por elemento. Junta a atualização com as reduções da iteração seguinte |
| `k_scatter` | val[p1(e)] = v(e) e, se p2(e) > 0, val[p2(e)] = v(e) | lê v, p1, p2; escreve em posições dispersas | COO → CSR (H e seu espelho) e J → Jᵀ. As posições são distintas, então não há corrida nem atômicos |
| `k_face_scatter` (novo) | v_full[ifr(i)] = v(i) | lê nfr, escreve nfr em posições dispersas | (Pᶠ)ᵀv. As fixas ficam zeradas desde o `prepare_jac` |
| `k_face_gather_axpy` (novo) | y(i) ← y(i) + ρ·w[ifr(i)] | leitura dispersa de w | Pᶠ(ρJᵀt) somado ao H_FF·p |
| hipSPARSE `SpMV` (CSR) | y = A x | ~12 B por entrada + x disperso | Rotina da biblioteca (rocSPARSE no AMD, cuSPARSE na NVIDIA), via `hipsparse_generic.f90` |

**Hardware, em geral:**
- Todas as operações do CG são de baixa intensidade aritmética: produtos internos, `axpy` e SpMV, todas limitadas por banda.
- **[estimativa]** A RX 9070 XT tem ~640 GB/s de GDDR6 e 64 MB de Infinity Cache. Vetores de até alguns milhões de doubles cabem no cache.
- A taxa de FP64 do RDNA4 é baixa em relação à de FP32 **[NÃO VERIFICADO]**, mas não limita, porque o gargalo é memória e latência.
- No lado da CPU (Ryzen 9 7900, DDR5), um núcleo sustenta talvez 20–30 GB/s em SpMV **[estimativa]**. Daí o ponto de corte observado: a GPU passa a ganhar quando o trabalho por iteração do CG (∝ nnz) supera a latência fixa de ~50 µs, a partir de nnz ~ 10⁵–10⁶.

---

## 8. Custo por iteração do Gencan e do CG

| | Forma montada | Sem montar |
|---|---|---|
| Montagem na CPU | O(Σₐ kₐ²) + `collapse` + `removenull` | O(nnz J) (cópia) |
| Memória da matriz | nnz(H_L) + Σ kₐ(kₐ+1)/2 | nnz(H_L) + 2·nnz(J) |
| H → GPU por iteração do Gencan | 8·nnz(M) bytes | 8·(nnz(H_L) + nnz(J)) bytes |
| Produto por iteração do CG | 1 SpMV com nnz(M) | 3 SpMV com nnz(H_L) + 2nnz(J), mais 2 kernels O(nfr) |
| Lançamentos por iteração do CG | ~5 | ~9 |
| Pré-condicionador | σI + BFGS | σI + ρdiag(JᵀJ) + BFGS |

---

## 9. Processo de implementação (10–11/12)

1. **Diagnóstico:**
   - contadores de tempo da rodada com Newton-KKT: o tempo fora do CG era 7× o Algencan inteiro nos problemas de matriz densa;
   - `gprof` no HUESTIS (build CPU, para não disputar a GPU com a rodada): ~70% em montar JᵀJ.
2. **Projeto:**
   - usar o modo não comprimido que o `lssit` de referência já tem, em vez de inventar uma interface nova. O `gencan.f90` não muda;
   - na GPU, manter J em índices originais e resolver a face com dois kernels, sem compactação.
3. **Implementação:**
   - Algencan: `evalhal`, ponteiro para o `lssit` no `aldata` e `hlnnzmax`;
   - `lssit.f90`: só o bloco `GENCAN_GPU` do `preparehv`;
   - `lssit_gpu.f90`: J/Jᵀ, `prepare_jac` e o produto;
   - 2 kernels novos;
   - `cgm_gpu`: retirada a trava de pré-condicionador com m + p > 0.
4. **Validação:**
   - `compare-cpu-ref.sh` com 0 diferenças e `test_cgm_gpu` OK;
   - CPU-jv contra GPU-jv: 13 problemas pequenos idênticos e 12 do regime denso, 8 com iterações idênticas;
   - controle de somas invertidas nos 4 divergentes **[NÃO VERIFICADO]**.
5. **Dois incidentes:**
   - a rodada em segundo plano recompilava a partir dos mesmos fontes durante a edição, e 62 problemas falharam ao compilar. As marcações foram retiradas e a regra foi registrada em `resultados/README.md`;
   - a fase de viabilidade ainda montava JᵀJ e abortava com `ierr -97`. Foi corrigida pelo mesmo caminho (§4.2), e os 5 problemas foram refeitos.

---

## 10. Limitações e próximos passos

- **Latência por iteração do CG (~50 µs):** domina os problemas pequenos.
  - Escolha automática CPU/GPU por tamanho (`usegpu`).
  - **[ABERTO]** Fundir os kernels pequenos (`face_scatter` com `update_p`, `gather_axpy` com `dots1`) e usar grafos HIP para reduzir lançamentos.
- **Número de iterações do CG com ρ grande:** é a fraqueza estrutural do CG dentro do LA. Ataca-se com pré-condicionamento. **[ABERTO]**
- **Secante estruturada (`truehp = .false.`, `applyhapp`):** H ≈ B + S + ρJᵀJ, com o mesmo J na GPU. Dispensa a avaliação de H_L, e é o cenário da proposta que falta.
