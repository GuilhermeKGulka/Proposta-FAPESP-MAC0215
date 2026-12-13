# O Algencan com o Gencan-CG, da matemática ao código

Este documento explica o algoritmo que usamos, do problema de otimização até a rotina Fortran e o kernel da GPU. Ele não repete o que já está em outros documentos:
- `docs/ALGENCAN_GPU.md`: o que mudou em relação ao Algencan 4.0.0;
- `docs/IMPLEMENTACAO_GPU.md`: os kernels e o custo de cada um;
- `docs/orientador/PRECOND.md`: a questão do pré-condicionador.

**Convenções:**
- As referências de código são `arquivo:linha` no estado do commit em que este documento entrou.
- Os caminhos são:
  - `algencan.f90` = `algencan-cg-gpu/sources/algencan.f90` (o Algencan 4.0.0 com as nossas mudanças);
  - `gencan.f90`, `cgm.f90`, `lssit.f90` = `gencan-cg-standalone-gpu/sources/`;
  - `lssit-ref` = `gencan-cg-standalone/sources/lssit.f90` (a referência, sem GPU).
- O que vem da literatura e não foi conferido no código leva **[LITERATURA]**, com a referência. O que não foi conferido em lugar nenhum leva **[NÃO VERIFICADO]**.

---

## 0. Visão geral em uma página

O problema é

```
minimizar f(x)  sujeito a  h(x) = 0   (m restrições de igualdade)
                           g(x) ≤ 0   (p restrições de desigualdade)
                           ℓ ≤ x ≤ u  (caixa)
```

O Algencan é um método de **Lagrangiano aumentado** (PHR: Powell–Hestenes–Rockafellar). As restrições h e g vão para a função objetivo como penalidade, e a caixa fica explícita. Cada **iteração externa** k faz três coisas:

1. Resolve aproximadamente o **subproblema com caixa**: minimizar L_ρ(x, λ, μ) sujeito a ℓ ≤ x ≤ u. Quem resolve é o **Gencan**, e esse é o laço das **iterações internas**.
2. Atualiza os multiplicadores λ, μ pela fórmula de primeira ordem.
3. Aumenta a penalidade ρ, se a viabilidade não melhorou o suficiente.

Opcionalmente, antes de cada subproblema, o Algencan 4.0.0 tenta a **aceleração Newton-KKT**: o método de Newton aplicado direto ao sistema KKT, com a MA57. Se der certo, o problema termina ali.

O Gencan é um método de **conjunto ativo** para caixas. Em cada iteração ele decide entre duas coisas:
- **ficar na face atual** (as variáveis que não estão na fronteira da caixa) e dar um passo de Newton truncado nas variáveis livres, usando o **gradiente conjugado (CG)**;
- **abandonar a face** com um passo de gradiente projetado espectral (SPG).

O CG resolve aproximadamente `H d = −g` nas variáveis livres, com região de confiança e pré-condicionador. Esta é a parte que levamos para a GPU: o CG só precisa de **produtos Hessiana-vetor**, e eles são SpMV.

```
algencan (algencan.f90:111)
 └─ algencanb (algencan.f90:309)               laço externo: λ, μ, ρ
     ├─ newtkktb (newtkkt.f90 do 4.0.0)        [opcional] Newton-KKT + MA57
     └─ gencanb (gencan.f90:607)               laço interno: subproblema com caixa
         ├─ evalal / evalnal                   L_ρ e ∇L_ρ (algencan.f90:867, 909)
         ├─ passo SPG (gencan.f90:864-906)     abandona a face
         └─ newtonls (gencan.f90:1003)         passo na face
             ├─ evalhal (algencan.f90:965)     H_L em COO e J ativo para o lssit
             ├─ comphpre (lssit.f90:346)       pré-condicionador
             ├─ preparehv (lssit.f90:135)      Hessiana da face (CPU ou GPU)
             └─ cgm (cgm.f90:19)               CG; se GPU, cgm_gpu
                 ├─ computehv                  H_L v + ρ Jᵀ(J v)
                 └─ applyhpre                  z = P⁻¹ r
```

---

## 1. O Lagrangiano aumentado (laço externo)

### 1.1 A função

Com multiplicadores λ ∈ ℝᵐ (igualdades) e μ ∈ ℝᵖ, μ ≥ 0 (desigualdades), o Lagrangiano aumentado PHR é

```
L_ρ(x, λ, μ) = f(x) + (ρ/2) [ Σ_i ( h_i(x) + λ_i/ρ )²  +  Σ_j max(0, g_j(x) + μ_j/ρ)² ]
```

(a menos de constantes em λ e μ). No código, `evalal` (`algencan.f90:867-905`) faz exatamente isso, com f, h e g escalados (`memev%scaledf`, `memev%scaledc`).

**Gradiente** (`evalnal`, `algencan.f90:909-961`):

```
∇L_ρ(x) = ∇f(x) + Σ_i λ̄_i ∇h_i(x) + Σ_j μ̄_j ∇g_j(x),
λ̄ = λ + ρ h(x),     μ̄ = max(0, μ + ρ g(x))
```

Os λ̄, μ̄ são os **multiplicadores deslocados**, guardados em `aldata%workr` (linhas 939-940). Uma desigualdade j é **ativa** para o L_ρ quando μ̄_j > 0 (`workl`, linhas 942-943). Só as restrições ativas entram no gradiente e na Hessiana.

**Hessiana.** Onde L_ρ é duas vezes diferenciável, ela vale

```
∇²L_ρ(x) = ∇²f + Σ λ̄_i ∇²h_i + Σ μ̄_j ∇²g_j  +  ρ J_A(x)ᵀ J_A(x)
         = H_L(x, λ̄, μ̄)                       +  ρ J_Aᵀ J_A
```

em que J_A é o Jacobiano das restrições ativas (igualdades mais desigualdades com μ̄ > 0). O termo `max(0, ·)²` não tem segunda derivada contínua: há uma descontinuidade quando μ̄_j passa por zero. Na prática, as desigualdades na fronteira são tratadas como ativas ou inativas pelo sinal de μ̄.

**No nosso código**, `evalhal` (`algencan.f90:965-1051`):
- devolve **só H_L** em COO (`halrow/halcol/halval`), calculada pelo CUTEst com os multiplicadores deslocados;
- copia o J escalado das restrições ativas para o `lssit` (`jsta/jlen/jvar/jval`, `constrin`), junto com o ρ, e marca `compressed = .false.` (linhas 1014-1049).

O produto que o CG usa é então `H_L v + ρ J_Aᵀ (J_A v)`, sem montar J_AᵀJ_A, que pode ser muito mais denso que J (uma linha densa de J vira um bloco denso).

### 1.2 Atualização dos multiplicadores

Depois do subproblema (`algencan.f90:614-620`):

```
λ ← λ + ρ h(x),     μ ← max(0, μ + ρ g(x))
```

Isto é, os multiplicadores novos são os deslocados no ponto encontrado. A justificativa vem da condição de primeira ordem do subproblema: se ∇L_ρ(x) ≈ 0 (na face), então `∇f + J_hᵀ λ̄ + J_gᵀ μ̄ ≈ 0`, que é a condição KKT do problema original com os multiplicadores (λ̄, μ̄).

**Salvaguarda** (`algencan.f90:588-590`): se algum λ sair de `[lammin, lammax]` = ±1/ε_mach (`algencan.f90:101-104`), **todos** são zerados antes do subproblema. A teoria (Andreani et al. 2008) usa multiplicadores **limitados** no subproblema para garantir a convergência global. O Algencan 4 zera em vez de projetar, e com uma caixa enorme, na prática, a salvaguarda só pega estouros (§9).

Também há a **falta de progresso na viabilidade** (`algencan.f90:656-699`): se `csupn` não diminuiu em 3 iterações externas seguidas, os multiplicadores são zerados.

### 1.3 A penalidade ρ

- **Valor inicial** (`algencan.f90:549-563`), com `rhoauto`:
  ```
  ρ₀ = 10 · max(1, |f(x₀)|) / max(1, ½‖c(x₀)‖²)
  ```
  limitado a `[√ε_mach, 1/√ε_mach]`. A ideia é equilibrar a parte da f e a parte da penalidade em L_ρ.
- **Atualização** (`algencan.f90:569-572`): ρ ← 10ρ (`rhomult`) se a inviabilidade `csupn` ou a complementaridade `ssupn` não caíram pelo menos à metade (`rhofrac = 0.5`) em relação à iteração externa anterior.
- **Desistência:** se ρ > 10²⁰, `istop = 4` (`algencan.f90:575-579`).

**Por que isso importa para o CG:** ρJ_AᵀJ_A tem autovalores da ordem de ρ·σ(J_A)², e H_L tem autovalores O(1). Com ρ grande, a Hessiana do subproblema fica muito mal condicionada, com um bloco "rígido" (direções em que as restrições mudam) e um "mole" (o núcleo de J_A). O CG sem um bom pré-condicionador sofre exatamente aí. É a causa dos estouros das famílias LISWET e MPC (PLANO §6), e é por isso que o Algencan 4.0.0 usa um método direto (MA57) no subproblema.

### 1.4 Tolerância do subproblema e paradas

- **Tolerância do Gencan** `epsopk` (`algencan.f90:545-566`): começa em √epsopt e cai 10× por iteração externa até epsopt. A primeira iteração externa tem `maxit = 10` iterações internas; as demais, 5000.
- **Medidas** (`algencan.f90:385-386`, `413-415`):
  - `csupn = max(|h|_∞, max(0, g)_∞)`: a inviabilidade;
  - `ssupn = max_j min(−g_j, μ_j)`: a complementaridade;
  - `nlpsupn = ‖P_[ℓ,u](x − ∇ℓ(x, λ, μ)) − x‖_∞`: o gradiente projetado do Lagrangiano, a otimalidade;
  - `bdsvio`: a violação da caixa, que deveria ser 0.
- **Saídas (`istop`):**

| `istop` | Significado | Onde |
|---|---|---|
| 0 | KKT depois de um subproblema (`csupn ≤ epsfeas`, `ssupn ≤ epscompl`, `nlpsupn ≤ epsopt`) | `algencan.f90:631-653` |
| 1 | KKT depois do Newton-KKT | `algencan.f90:507-513` |
| 2 | viável, mas o Gencan falhou 3 vezes seguidas (`innistop ≠ 0`) | `algencan.f90:701-712` |
| 3 | `maxoutit` atingido | `algencan.f90:440-444` |
| 4 | ρ > 10²⁰ | `algencan.f90:575-579` |
| 5, 6 | o melhor ponto é o inicial (5), ou a fase de viabilidade terminou (6) | `algencan.f90:247-298`, no `algencan` |

O `istop = 2` é o "sem KKT" mais comum nas nossas tabelas: o ponto é viável, mas o Gencan-CG não consegue reduzir o gradiente projetado até a tolerância.

---

## 2. O Gencan (laço interno): conjunto ativo para caixas

O subproblema é `min F(x) s.a. ℓ ≤ x ≤ u`, com F = L_ρ(·, λ, μ). Notação: g = ∇F(x), P(·) = projeção na caixa (`project`, `gencan.f90:1262`) e g_P = P(x − g) − x, o gradiente projetado contínuo (`gencan.f90:736-742`).

### 2.1 Faces

A **face** de x é o conjunto dos pontos da caixa com as mesmas variáveis na fronteira. As **variáveis livres** de x são as que não estão (relativamente) num limite (`frvar`, `gencan.f90:819-820`, tolerância relativa de 10⁻¹²). As outras ficam fixas enquanto o Gencan "fica na face", e a face muda quando uma variável livre bate num limite ou uma presa é solta.

### 2.2 Ficar ou sair da face

Defina g_I = g_P restrito às livres, o **gradiente interno** (`gisupn`, `gencan.f90:838`). O Gencan fica na face e faz uma **iteração interna à face** se

```
‖g_I‖_∞ ≥ r ‖g_P‖_∞   e   ‖g_I‖₂ ≥ r ‖g_P‖₂,     r = 0,1
```

(`gencan.f90:846`). Senão, a parte do gradiente que aponta para fora da face domina, e ele faz uma **iteração de abandono** (SPG). A intuição: só vale a pena trabalhar a fundo na face (Newton) se ainda houver muito a ganhar dentro dela O artigo de 2002 chama esse parâmetro de η, também 0,1 (§9).

### 2.3 Iteração de abandono: gradiente projetado espectral (SPG)

`gencan.f90:860-906`:
- **Passo espectral** (Barzilai–Borwein): `λ_SPG = sᵀs / sᵀy` com s = x_k − x_{k−1} e y = g_k − g_{k−1}, limitado a `[10⁻¹⁶, 10¹⁶]`. Na primeira iteração, ou se sᵀy ≤ 0, usa `max(1, ‖x‖_∞)/‖g‖_∞`.
- **Ponto tentativo:** `x_t = P(x − λ_SPG g)`, com direção d = x_t − x.
- **Busca linear de Armijo** com interpolação quadrática segura: aceita se `F(x + t d) ≤ F(x) + γ t gᵀd`, com γ = 10⁻⁴. Senão, t vem do mínimo da quadrática interpolante se cair em `[0,1t, 0,9t]`; caso contrário, t ← t/2.

O SPG é barato (sem Hessiana) e garante a convergência global. Ele é o "motor" que identifica a face certa.

### 2.4 Iteração interna à face: Newton truncado com CG (`newtonls`)

`gencan.f90:1003-1233`:

1. **Raio da região de confiança** do CG (`cgdel`, 1019-1023): `max(100, 100‖x‖_∞)` na primeira iteração; depois, `max(10⁴, 10‖s‖_∞)`. É uma caixa ‖d‖_∞ ≤ Δ, não uma bola.
2. **Tolerância do CG** (`cgeps`, 1025-1026): interpolação log-linear entre 0,1 (longe da solução) e 10⁻⁸ (perto), em função de ‖g_P‖_∞ (os coeficientes são calculados em 719-725). Longe da solução o CG é bem truncado, e perto ele resolve com precisão: Newton inexato no estilo Dembo–Eisenstat–Steihaug.
3. **Hessiana** (1028-1034):
   - com `truehp`, chama `evalh` (o nosso `evalhal`), que entrega H_L em COO e J no `lssit`;
   - senão, `comphapp` monta a aproximação secante estruturada (§4.4).
4. **Pré-condicionador:** `comphpre` (1036-1038), §4.
5. **Hessiana da face:** `preparehv` (1043-1045). Na CPU, renumera e compacta o COO para as `nfr` livres, e também o J, no modo não comprimido (`lssit-ref:106-170`). Na GPU, monta o CSR da face (`lssit_gpu_prepare`, `lssit.f90:157-165`).
6. **CG:** `cgm` (1050-1056), §3.
7. **Salvaguardas da direção** (1062-1076): se ‖d‖ > a₁‖g_P‖, com a₁ = 10⁸, ela é encolhida. Se d não for suficientemente de descida (`gᵀd > −a₂ ‖g_P‖²`, a₂ = 10⁻¹⁶), d vira uma combinação convexa de d com −g.
8. **Passo máximo viável** `amax` (1080-1104) e **busca linear** (1106-1230):
   - se o passo unitário sai da caixa, tenta o passo projetado na face (`projinface`) e aceita se houver decréscimo simples;
   - senão, Armijo com backtracking a partir de `t = min(1, amax)`. Se o passo bate exatamente na fronteira com decréscimo simples, ele é aceito, e a variável que bateu passa a ser presa: a face muda.
9. **Extrapolação** (`gencan.f90:913-977`): se o passo cheio foi aceito (`extrecom`), tenta x + 2^k t d, k = 1, 2, … (até `texmax = 20`), projetando, enquanto F diminuir. Depois de 3 falhas seguidas ela é inibida.

### 2.5 Paradas do Gencan (`innistop`)

`gencan.f90:781-815`:

| `istop` | Significado |
|---|---|
| 0 | ‖g_P‖_∞ ≤ eps (`epsopk`) |
| 6 | F ≤ ftarget (−10¹²) |
| 8 | F sem melhorar em mais de 3 iterações seguidas |
| 10 | `maxit` atingido |

---

## 3. O gradiente conjugado do Gencan (`cgm`)

`cgm.f90:19-352`. Ele resolve aproximadamente `min q(d) = gᵀd + ½ dᵀHd` nas variáveis livres, com ‖d‖_∞ ≤ Δ, onde H é a Hessiana da face (H_L + ρJ_AᵀJ_A, restrita às livres). É o CG de Steihaug–Toint, com região de confiança na norma do máximo e testes extras.

**Por iteração:**
1. Pré-condiciona: `z = P⁻¹ r` (`applyhpre`, `cgm.f90:136`). O vetor é expandido para n posições (`rfull`) porque o pré-condicionador é definido em ℝⁿ.
2. Calcula a direção: `p = −z + β p`, com β = zᵀr / (zᵀr)_anterior (Fletcher–Reeves pré-condicionado). Se `pᵀr > 0`, p troca de sinal.
3. Faz o **produto** `Hp` (`computehv`, `cgm.f90:176`). É o único passo caro, e no modo GPU é SpMV.
4. Calcula `amax`, o passo até a borda da caixa ‖d‖_∞ ≤ Δ.
5. Escolhe o passo: se `pᵀHp > 0`, α = min(amax, zᵀr / pᵀHp). Na iteração 0 com curvatura ≤ 0, vai até a borda (`negcur`). Nas demais, para (`cginfo = 7`).
6. **Condição de ângulo** (`cgm.f90:225-240`): se o d novo não for de descida para F, ou tiver ângulo ruim com −g, para (`cginfo = 3`). Se isso acontecer na iteração 0 com pré-condicionador, o CG **reinicia sem ele** (`restarted`).
7. Atualiza d, r = r + αHp e q.

**Paradas (`cginfo`):**

| `cginfo` | Significado |
|---|---|
| 0 | ‖r‖ ≤ eps·‖g‖ (com pelo menos 4 iterações) ou ‖r‖² ≤ ε_mach |
| 1 | atingiu a borda da região de confiança |
| 3 | condição de ângulo |
| 4 | 5 iterações seguidas com progresso em q < 10⁻⁸ do melhor |
| 5 | d já cruza a caixa original: o passo útil seria ≤ 10% de d |
| 6 | iterados consecutivos iguais |
| 7 | curvatura não positiva |
| 8 | `max(4, maxit)` iterações, com maxit = nfr |

**Custo por iteração:**
- **CPU:** um produto Hessiana-vetor (nnz(H_L face) + 2 nnz(J_A face) multiplicações e somas), um `applyhpre` (O(n): uma divisão diagonal e dois produtos internos com s e `psmdy`) e uns 5 produtos internos e axpys O(nfr).
- **GPU** (`cgm_gpu.f90`): as mesmas contas em kernels, com uma sincronização por iteração (os escalares de parada voltam para a CPU).
- **Quem ganha:** o produto domina quando nnz ≫ nfr. Abaixo de ~10⁵ entradas por produto, a latência dos lançamentos (~50 µs por iteração) supera o ganho de banda, e a CPU vence (PLANO §6).

---

## 4. O pré-condicionador (`comphpre`/`applyhpre`)

### 4.1 Construção

Código: `lssit-ref:296-444`; versão com as macros de teste: `lssit.f90:346-504`.

Na chamada, o Gencan passa o par (s, y) da última iteração, s = x_k − x_{k−1} e y = ∇F(x_k) − ∇F(x_{k−1}). Na primeira iteração, o par vem de uma diferença finita na direção de g_P (`gencan.f90:703-717`). Com eles, o `comphpre` monta

```
P = D + Q,   D = θ I + diag(ρ J_Aᵀ J_A),
```

e guarda o que o `applyhpre` precisa:
- `pdiag = diag(ρ J_Aᵀ J_A)` (linhas 352-362): soma de ρ J_ji² por variável, sobre as restrições ativas;
- `θ = plspg = sᵀ(y − pdiag ∘ s) / sᵀs`, limitado a `[10⁻¹⁰, lspgmax]`. Se o numerador for ≤ 0, θ = 10⁻¹⁰ (linhas 368-373);
- Q, a **correção BFGS** de D pelo par (s, y): a única matriz de posto ≤ 2 tal que (D + Q) seja a atualização BFGS de D. Em consequência, P satisfaz a **equação secante** `P s = y`. O código guarda P⁻¹ na forma fechada da atualização BFGS inversa:
  ```
  P⁻¹ r = D⁻¹ r + [ (w sᵀ + s wᵀ) r ] / sᵀy − [ wᵀy · s sᵀ r ] / (sᵀy)²,   w = s − D⁻¹ y
  ```
  (`psmdy` = w, `psmdyty` = wᵀy; linhas 384-387 e 433-441). A correção só entra se o ponto continua na mesma face (`sameface`) e se `sᵀy > √ε_mach ‖s‖ ‖y‖` (curvatura positiva o bastante). Senão, P = D.

`applyhpre` custa O(n): uma divisão elemento a elemento e dois produtos internos.

### 4.2 Por que cada pedaço

- **θI é a parte espectral.** O quociente de Rayleigh `sᵀy / sᵀs` estima a curvatura média de F na direção do último passo (o mesmo número do passo SPG, só que invertido). Um múltiplo da identidade sozinho **não muda** o CG (o CG é invariante à escala do pré-condicionador). Quem muda é a combinação com a diagonal e com a correção BFGS.
- **Q é BFGS de memória mínima** (um par só). Ela faz P concordar com a Hessiana verdadeira na direção s, onde a informação é mais recente.
- **diag(ρJ_AᵀJ_A) é a parte estruturada.** No Lagrangiano aumentado, o bloco ρJ_AᵀJ_A é conhecido exatamente (J é calculado) e domina a Hessiana quando ρ é grande. Pôr a sua diagonal em P é um pré-condicionador de Jacobi para a parte "rígida". O θ passa então a estimar só o que **sobra**, a curvatura de H_L: `sᵀ(y − diag(ρJᵀJ)s) / sᵀs`.

### 4.3 Onde isso pode dar errado com a Hessiana verdadeira (hipótese H2)

O θ desconta da curvatura observada só a **diagonal** de ρJ_AᵀJ_A, mas `y ≈ (H_L + ρJ_AᵀJ_A)s` contém a matriz inteira. Então

```
sᵀy − sᵀ diag(ρJᵀJ) s ≈ sᵀ H_L s + ρ Σ_j [ (Σ_i J_ji s_i)² − Σ_i J_ji² s_i² ]
                         = sᵀ H_L s + ρ Σ_j Σ_{i≠k} J_ji J_jk s_i s_k
```

O segundo termo é a parte fora da diagonal de ρJᵀJ. Ele tem sinal qualquer e escala com ρ. Com ρ grande, ele domina, e o numerador fica negativo com frequência: θ cai no piso de 10⁻¹⁰. Aí, para uma variável i **fora** de toda restrição ativa, D_ii = 10⁻¹⁰, e o P⁻¹ amplifica essa componente por 10¹⁰. A direção do CG fica dominada por essas componentes, e o Gencan dá passos minúsculos. Isso combina com o que vimos em EG3, LUKVLI5 e LCH: milhares de iterações internas e passos de 10⁻¹⁰.

Na `semdiag`, θ = sᵀy/sᵀs é sempre da ordem da curvatura média, e nenhuma componente fica com escala absurda.

**[NÃO VERIFICADO]:** quantas vezes θ cai no piso. O teste direto é o item 2 do PRECOND.md §7.

### 4.4 Para que caso o termo foi feito

O comentário do próprio `comphpre` (`lssit-ref:310-321`) diz que P é o pré-condicionador "para a matriz H = B + S + ρAᵀA". Essa é a **aproximação secante estruturada** do `comphapp` (`lssit-ref:449-545`), usada com `truehp = .false.`: joga fora os termos de segunda ordem (H_L), mantém ρAᵀA exata e corrige com uma parte espectral S e uma BFGS B. Nesse caso, H_L não está disponível, θ é a única estimativa dela, e descontar a parte conhecida faz sentido. Esse foi o caso em que o pré-condicionador nasceu. O uso posterior foi mais amplo, como se vê abaixo.

**Por que o termo nunca tinha agido nos nossos testes** (verificado no código e no git):
- No Gencan isolado (`cutestma`), m = p = 0, então `constrin` é sempre falso e `pdiag = 0`.
- No primeiro Algencan-CG (commit `0bbb9de`), o `lssit` era criado sem restrições (`lssitini(evalnal, .true., hlnnzmax, 0, n, 0, 0, …)`) e o `evalhal` montava H_L + ρJᵀJ em modo comprimido. Também ali `pdiag = 0`, então o pré-condicionador era, de fato, a `semdiag`.
- Ele passou a agir quando deixamos de montar JᵀJ e passamos J e ρ ao `lssit` (modo não comprimido; commits `796c8fa` e `59d393c`). Foi aí que EG3, LUKVLI5, LCH e LUKVLI17 pioraram.

Ou seja: **nós não acrescentamos o termo; ativamos um código que estava dormente no Gencan-CG de referência**.

**Mas o termo não é exclusivo do caso secante na história do Algencan** (ver §9):
- o artigo que o propõe (Birgin & Martínez, COAP 2008) o testa só com produtos aproximados (quocientes incrementais e quasi-Newton);
- os Algencan 2.2.1 e 3.1.1 o usavam **por padrão com a Hessiana verdadeira** (`hptype = 'TRUEHL'`/`'TRUEHP'` com `precond = 'QNCGNA'`/`'QNGN'`), com `pdiag` calculado do J guardado na avaliação do gradiente;
- conferimos isso nos fontes do 3.1.1: `algencan.f90:123-137`, `happrox.f90:210-308` e `evalal.f90:164-169`.

Então a combinação "Hessiana verdadeira + ρ·diag(JᵀJ)" é a do Algencan antigo, e o nosso modo não comprimido a reproduz. O que falta na literatura é **um experimento com a Hessiana verdadeira comparando o CG com e sem o termo**. O mais perto disso são os nossos 32 problemas de 11/12 (PRECOND.md §6), em que a `semdiag` foi melhor.

---

## 5. A aceleração Newton-KKT

`newtkkt.f90` do Algencan 4.0.0, chamada em `algencan.f90:446-539`, a não ser com `-DALGENCAN_ACEL=OFF`.

Antes de cada subproblema, o Algencan tenta até 10 iterações de **Newton no sistema KKT**, partindo do (x, λ) atual:
- **Escolha das equações:** uma desigualdade g_j ≤ 0 entra como a equação `max(g_j, −μ_j) = 0`. Se o máximo é g_j, ela vira uma igualdade; senão, μ_j = 0 e ela sai. Os limites da caixa são tratados do mesmo jeito: uma variável presa sai do sistema.
- **O sistema**, só nas variáveis livres e nas restrições escolhidas:
  ```
  [ H_L + σI   J_Eᵀ ] [Δx]     [ ∇ℓ ]
  [ J_E        0    ] [Δλ] = − [ c_E ]
  ```
- **Fatoração:** a MA57 (LDLᵀ esparsa e simétrica indefinida) dá também a **inércia**. Se o número de autovalores negativos não é m + pinc (ou a matriz é singular), aumenta σ: 10⁻⁸·escala, depois ×10 (`newtkkt.f90:523-546`).
- **Resultado:** se o ponto final satisfaz KKT com a tolerância cheia, e o ponto de partida já estava a √tolerância, termina com `istop = 1`. Senão, descarta e faz o subproblema.

**Para nós:** Newton-KKT converge quadraticamente quando o conjunto ativo está certo, e por isso o Algencan 4.0.0 termina tantos problemas com poucas iterações externas. Ele é **inerentemente direto** (sistema indefinido, inércia), não se faz com CG, e fica na CPU nos dois modos. Na divisão do tempo de 11/12 ele levou ~45% (PLANO §6), o que dilui o ganho da GPU. Por isso o benchmark CPU × GPU de 13/12 roda sem aceleração.

---

## 6. A fase de viabilidade

Se o Algencan termina sem ponto KKT nem viável, `algencan` chama o Gencan sobre `½‖c(x)‖²` (`feasgenuncb`/`feasgencanb`, em `feasgencan.f90`; chamada em `algencan.f90:256-272`), com até 50000 iterações, e termina com `istop = 6`. O `evalhsqf` entrega ao `lssit` o seu próprio J, com ρ = 1. Por isso o `constrin` é zerado antes (`algencan.f90:264-266`).

---

## 7. Mapa computacional: onde está cada conta e onde entra a GPU

| Etapa | Rotina | Onde roda | Custo típico |
|---|---|---|---|
| f, c, ∇f, J, H_L | CUTEst via `memev` (cache das avaliações) | CPU | ~20% do tempo (divisão de 11/12) |
| L_ρ, ∇L_ρ | `evalal`, `evalnal` | CPU | O(n + nnz J) |
| H_L em COO + J ativo | `evalhal` | CPU | avaliação CUTEst + cópia de J |
| Pré-condicionador | `comphpre` | CPU (sempre) | O(n + nnz J) |
| Hessiana da face | `preparehv` | CPU: compacta o COO; GPU: CSR da face, `pos1/pos2`, envia os valores | O(nnz) por passo de Newton; o padrão só é refeito quando a face ou a estrutura mudam |
| CG | `cgm` / `cgm_gpu` | CPU ou GPU | (it. do CG) × (SpMV + O(nfr)) |
| Busca linear, SPG, extrapolação | `gencanb`, `newtonls` | CPU | avaliações de F e ∇F |
| Newton-KKT | `newtkktb` + MA57 | CPU | fatoração esparsa, ~45% quando ligado |

**O produto na GPU:** `H_L v + ρ Jᵀ(J v)` com três SpMV do hipSPARSE (H_L simétrica guardada com espelho; J e Jᵀ). Os detalhes e o custo de cada kernel estão em `docs/IMPLEMENTACAO_GPU.md`.

**Por que a GPU só ganha acima de ~10⁵ entradas por produto:**
- cada iteração do CG tem uma latência fixa de lançamentos e uma sincronização (~50 µs);
- o SpMV é limitado por banda: com nnz pequeno, a CPU (com o vetor no cache) é mais rápida que essa latência;
- há o custo fixo de criar o contexto e alocar a memória, ~0,1–0,2 s por execução.

Nas rodadas de 08–10/12 (sem aceleração, JᵀJ montado), a GPU ganhou 76% das vezes entre 10⁵ e 3·10⁵ entradas e 100% acima de 3·10⁵, com 8–13× de mediana acima de 10⁶.

---

## 8. Glossário dos nomes do código

| Nome | Onde | Significado |
|---|---|---|
| `outiter`, `totiter` | `algencanb` | iterações externas; soma das internas |
| `epsopk` | `algencanb` | tolerância do subproblema na iteração externa k |
| `workr`, `workl` | `aldata` | multiplicadores deslocados λ̄, μ̄; restrição ativa |
| `csupn`, `ssupn`, `nlpsupn`, `bdsvio` | `algencanb` | inviabilidade, complementaridade, otimalidade, violação da caixa |
| `frvar`, `nfr`, `ifr` | `gencanb` | variável livre; número de livres; índices das livres |
| `gpsupn`, `gisupn` | `gencanb` | ‖g_P‖_∞; ‖g_P‖_∞ nas livres |
| `lspg` | `gencanb` | passo espectral do SPG |
| `cgdel`, `cgeps` | `newtonls` | raio (norma do máximo) e tolerância relativa do CG |
| `truehp` | `lssit` | Hessiana verdadeira (`.true.`) ou aproximação secante estruturada |
| `compressed` | `lssit` | `.true.`: tudo em `hrow/hcol/hval`; `.false.`: H_L no COO mais J e ρ à parte |
| `hne`, `hnnzmax` | `lssit` | entradas do COO de H; capacidade |
| `jsta`, `jlen`, `jvar`, `jval`, `constrin`, `jne` | `lssit` | J por linhas (restrição j: início, tamanho, colunas, valores, ativa?) |
| `pdiag` | `lssit` | diag(ρJ_AᵀJ_A) (zero na `semdiag`) |
| `plspg` | `lssit` | θ, a parte espectral do pré-condicionador |
| `psmdy`, `psmdyty` | `lssit` | w = s − D⁻¹y e wᵀy, da correção BFGS |
| `sameface` | `lssit` | o par (s, y) é da mesma face (senão, P = D) |
| `hlspg`, `hds`, `hstds` | `lssit` (`comphapp`) | análogos da aproximação secante estruturada |
| `cginfo` | `cgm` | motivo da parada do CG (§3) |
| `innistop` | `algencanb` | `istop` do Gencan (§2.5) |

---

## 9. O que a literatura diz

Os artigos foram lidos nos preprints do site do Birgin (IME-USP); as páginas citadas são dos preprints, exceto no SIOPT. A versão publicada do artigo de COAP 2008 e o livro SIAM 2014 não foram acessados. As notas completas ficaram fora do repositório.

| Artigo | O que interessa aqui |
|---|---|
| Birgin & Martínez, *Large-scale active-set box-constrained optimization method with spectral projected gradients*, COAP 23 (2002) | O **Gencan** (ver abaixo) |
| Andreani, Birgin, Martínez & Schuverdt, *On Augmented Lagrangian methods with general lower-level constraints*, SIAM J. Optim. 18 (2008) | O **Lagrangiano aumentado** com restrições de nível inferior (ver abaixo) |
| Birgin & Martínez, *Structured minimal-memory inexact quasi-Newton method and secant preconditioners for Augmented Lagrangian Optimization*, COAP 39 (2008) | A **origem do pré-condicionador** (ver abaixo) |
| Birgin & Martínez, *Improving ultimate convergence of an Augmented Lagrangian method*, OMS 23 (2008) | O primeiro **Newton-KKT** (ver abaixo) |
| Birgin & Martínez, *Complexity and performance of an Augmented Lagrangian algorithm*, OMS 35 (2020) | O **Algencan 4**, base do nosso código (ver abaixo) |
| Andretta, Birgin & Martínez, Optimization 54 (2005) | Região de confiança euclidiana com Moré–Sorensen (fatoração), não CG. Lido só por alto |

**Gencan (COAP 2002):**
- §3: faces, g_P e g_I; fica na face se ‖g_I‖ ≥ η‖g_P‖ (η = 0,1), senão SPG. No nosso código é o `r = 0,1` (§2.2).
- §2: busca linear com Armijo, condição β e extrapolação.
- §4: o CG de Newton truncado tinha **bola euclidiana** Δ = max(0,1; 10‖x_k − x_{k−1}‖) e **nenhum pré-condicionador** (§5, p. 19: "the conjugate gradient method … is also used without preconditioning"). A tolerância do CG ia de 0,1 a 10⁻⁵ em função de log‖g_P‖.
- O nosso `cgm` usa a norma do máximo, Δ_min = 10⁴ e tolerância final de 10⁻⁸: é uma evolução posterior.

**Lagrangiano aumentado (SIOPT 2008):**
- Alg. 3.1:
  - λ ← λ̄ + ρh e μ ← max(0, μ̄ + ρg);
  - λ̄ e μ̄ projetados em caixas [λ_min, λ_max] e [0, μ_max];
  - ρ ← γρ (γ = 10) se max(‖h‖_∞, ‖σ‖_∞) não cai a τ = 0,5 do anterior, com σ_i = max(g_i, −μ_i/ρ).
- Por que os multiplicadores são limitados: para manter a propriedade de penalidade externa (λ̄²/ρ → 0) e a convergência global (pontos-limite viáveis com CPLD são KKT).
- Na implementação (§6, p. 1300): "Gencan with second derivatives and a CG-preconditioner [COAP 2008]".

**O pré-condicionador (COAP 2008, preprint de 2006, §2):**
- A Hessiana do Lagrangiano aumentado é escrita como ∇²f + A(x) + B(x), com A = ρ J_AᵀJ_A (a parte de Gauss-Newton) e B = os termos de segunda ordem das restrições.
- **A aproximação quasi-Newton** (eqs. 3–5) é o nosso `comphapp`:
  - σ = (y − As)ᵀs / sᵀs, limitado a [10⁻¹⁰, 10¹⁰];
  - H = BFGS(A + σI) com o par (s, y), só na mesma face e com sᵀy > 10⁻⁸‖s‖‖y‖.
- **O pré-condicionador** (eqs. 6–7) é o nosso `comphpre`:
  - D = Diag(A);
  - σ_P = (y − Ds)ᵀs / sᵀs, com as mesmas salvaguardas;
  - H_P = BFGS(D + σ_P I), aplicado pela inversa BFGS.
  - Como D ignora ∇²f e B, ele só é bom quando A domina. Os autores dizem que isso vale "in many iterations (but not all!)" (§3, p. 8).
- **Os experimentos** aplicam o pré-condicionador ao Newton truncado com **quocientes incrementais** ("Algencan-tn-p") e ao híbrido ("Algencan-h-p", que vira o padrão). Não há experimento com a Hessiana verdadeira.
- **Uso posterior:** o SIOPT 2008 e os fontes dos Algencan 2.2.1 e 3.1.1 (§4.4) mostram que os autores passaram a usá-lo com a Hessiana verdadeira, por padrão.

**Newton-KKT (OMS 2008):**
- É tentado depois que o Algencan chega a √ε.
- Adivinha as ativas por g_i ≥ −ε̂ e pelas variáveis presas nos limites. Troca g_i ≤ 0 por g_i + s_i²/2 = 0 (folga ao quadrado), faz até 5 iterações com a MA27 e volta a apertar ε̂ se falhar.
- A conclusão (§6) observa que a matriz esparsa direta "destroys the matrix-free advantages".

**Algencan 4 (OMS 2020):**
- **Base do nosso código:**
  - escala à la Ipopt;
  - parada em 10⁻⁸ (inviabilidade não escalada, otimalidade e complementaridade escaladas);
  - multiplicadores fora das caixas (±10¹⁶) vão **a zero**, sem projeção (é o `algencan.f90:588-590`);
  - ρ₁ = 10·max(1, |f|)/max(1, ‖c‖²/2).
- **Newton-KKT do 4.0.0:**
  - é tentado **a cada iteração externa, antes do subproblema**, com até 10 iterações no sistema KKT semissuave (complementaridade pela função min), e não adivinha o conjunto ativo;
  - descarta o resultado se a inércia estiver errada;
  - aceita e para se o ponto de partida já satisfazia KKT com √ε.
- **No subproblema, o 4.0.0 abandonou o CG:** usa a MA57 na Hessiana do Lagrangiano aumentado (que pode ficar densa por ρJᵀJ) ou no sistema aumentado [H_L Jᵀ; J −I/ρ], escolhendo um dos dois dinamicamente (§5.2). **Por isso o projeto (CG na GPU dentro do Algencan 4) volta ao desenho do Algencan 3**, e o pré-condicionador do CG não tem recomendação no artigo de 2020.

**O que a literatura não responde:**
- qual pré-condicionador usar com a Hessiana verdadeira e ρ grande;
- se o piso σ_min = 10⁻¹⁰ do σ_P é um problema quando D é grande (a hipótese H2).

Nenhum artigo lido traz um experimento sobre isso. É uma pergunta legítima para o orientador e um resultado possível do projeto.
