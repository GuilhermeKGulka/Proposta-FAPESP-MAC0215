# Pré-condicionador do CG no Algencan com Gencan-CG

Este documento serve para que o orientador, ou um assistente trabalhando na máquina dele, aplique as mudanças no Algencan 4.0.0, reproduza os testes e analise uma questão sobre o pré-condicionador do Gencan-CG.

A questão é se o termo ρ·diag(JᵀJ), que o `comphpre` de referência soma ao pré-condicionador quando a Hessiana chega no modo "não comprimido", deve ou não entrar quando a Hessiana do Lagrangiano é explícita (`truehp = .true.`).

## Arquivos deste diretório

| Arquivo | O que é |
|---|---|
| `algencan-cg.patch` | Algencan 4.0.0 → Algencan com o Gencan-CG no subproblema. Aplica-se sobre `algencan-4.0.0/sources/` com `patch -p1`. Altera `algencan/algencan.f90`, `algencan/feasgencan.f90`, `algencan/memev.f90` e `interfaces/cutest/algencanma-forcutest.f90`. |
| `precond.patch` | As variantes do pré-condicionador no `lssit.f90` do Gencan-CG de referência (`gencan-cg-standalone/sources/`), com `patch -p1` dentro desse diretório. |
| `compila.sh` | Copia os fontes originais, aplica os dois patches e compila um executável para um problema CUTEst, só CPU, sem HIP e sem CMake. |
| `PRECOND.md` | Este documento. |

Os patches só acrescentam código. Sem macros, o comportamento é o do Algencan 4.0.0 com o Gencan-CG de referência e com a aceleração Newton-KKT. As macros são:

| Macro | Efeito |
|---|---|
| `ALGENCAN_SEM_ACEL` | O Algencan não tenta a aceleração Newton-KKT: é o Lagrangiano aumentado puro. |
| `LSSIT_PRECOND_SEMDIAG` | O `comphpre` não soma ρ·diag(JᵀJ) ao pré-condicionador. |
| `LSSIT_SEM_PRECOND` | O `comphpre` devolve `inform = 1`, e o Gencan chama o CG sem pré-condicionador. |

Outras duas macros aparecem no `algencan-cg.patch` e não importam aqui: `GENCAN_TIMING` (contadores de tempo) e `ALGENCAN_REF` (o mesmo driver ligado ao Algencan original).

**Conferência feita.** Os fontes originais mais os dois patches, compilados pelo `compila.sh`, reproduzem exatamente o nosso build (CMake, CPU) no AUG3DQP com `ACEL=OFF PRECOND=semdiag`: o mesmo `f` em todos os dígitos e as mesmas 12 iterações externas e 65 internas.

## 1. O que o `algencan-cg.patch` faz

O Gencan com MA57 (`bmgencan` + `lss`) dá lugar ao Gencan com gradiente conjugado (`modgencan` + `lssit`, de `gencan-cg-standalone`) no subproblema do Lagrangiano aumentado:

- **Criação do `lssit`.** Um único `lssit` é criado em `algencan` com `lssitini(evalnal, truehp=.true., hlnnzmax, jnnzmax, n, m, p, lssit)` e passado a `algencanb`, `feasgenuncb` e `feasgencanb`.
- **Aceleração.** O `lss` (MA57) continua existindo, mas só para a aceleração Newton-KKT, que é a do original. Com `ALGENCAN_SEM_ACEL`, ela não é tentada.
- **Chamada ao Gencan.** As chamadas `gencanb`/`genuncb` passam `truehp = .true.` (Hessiana explícita) no lugar de `hfixstr`, e `precond = .true.`.
- **`evalhal` e `evalhsqf` não montam mais H_L + ρJᵀJ** nem a matriz aumentada da MA57. Eles devolvem só H_L em COO e copiam para o `lssit`:
  - o J **escalado** das restrições ativas (`constrin`), linha a linha (`jsta`, `jlen`, `jvar`, `jval`);
  - o ρ (no `evalhsqf`, ρ = 1 e o J não é escalado);
  - `compressed = .false.`.

  Essa marcação vem depois do `compressed = .true.` que o Gencan faz antes de chamar o `evalh` (`gencan.f90:1021` da referência). É o único jeito de entrar no modo não comprimido previsto pelo `lssit` de referência: nenhum outro trecho dela põe `compressed = .false.`.
- **Produto Hessiana-vetor.** No modo não comprimido, o `computetruehv` de referência (`lssit.f90:201`) faz H v = H_L v + ρ Jᵀ(J v) sem montar JᵀJ. Validamos esse produto contra a montagem explícita: mesmas trajetórias no HS10 e em 12 problemas na CPU.
- **Driver CUTEst.** `hlnnzmax = nnz(H_L)` (no original é `huge(1)`), o tempo de parede e, sob `GENCAN_TIMING`, o `medicao.txt`.

## 2. O pré-condicionador de referência

Fica no `lssit.f90` de referência e é usado pelo Gencan em `gencan.f90:1029` e `1036`:

- `comphpre` (`lssit.f90:296`) monta o pré-condicionador uma vez por passo de Newton, antes do CG;
- `applyhpre` (`lssit.f90:396`) aplica z = P⁻¹ r a cada iteração do CG (`cgm.f90:124`).

Pelo comentário no próprio fonte, para H = B + S + ρAᵀA o pré-condicionador é

  P = Q + E + D_A,  com D_A = diag(ρAᵀA), E = θI, D = E + D_A,

onde A é o J das restrições ativas, e:

- **D_A:** é o `pdiag`, calculado exatamente do J que está no `lssit`;
- **θ:** é o `plspg`. Vale θ = sᵀ(y − D_A s)/sᵀs, limitado a [10⁻¹⁰, `lspgmax`]. Quando sᵀy − sᵀD_A s ≤ 0, o código fixa θ = 10⁻¹⁰ (`lssit.f90:370`);
- **Q:** é a correção BFGS de posto 2 sobre D. Ela usa `psmdy = s − D⁻¹y` e só entra se a face não mudou (`sameface`) e sᵀy > ε‖s‖‖y‖.

O ponto central é a diferença entre os dois modos:

- **Modo comprimido** (o caller entrega a Hessiana inteira, como no `cutestma`/`toyprob` de referência): não há J no `lssit`, então D_A = 0 e P = BFGS + θI, com θ = sᵀy/sᵀs.
- **Modo não comprimido** (o caller entrega H_L e J separados): D_A = diag(ρJᵀJ), e θ passa a estimar só o "resto", isto é, H_L.

**Consequência.** A mesma Hessiana gera pré-condicionadores diferentes conforme o caller a entregue montada ou separada. Na nossa primeira versão do Algencan-CG, que montava H_L + ρJᵀJ, o pré-condicionador era o do modo comprimido, igual à variante `semdiag` abaixo. Quando passamos a não montar JᵀJ, ele mudou sem que tivéssemos pedido.

## 3. Hipóteses (não verificadas)

- **H1: o termo foi pensado para o caso secante.** A estrutura B + S + ρAᵀA e o nome "secant preconditioner" sugerem `truehp = .false.`, em que H_L não está disponível e θ é a única estimativa dela. Isso parece vir de Birgin & Martínez, "Structured minimal-memory inexact quasi-Newton method and secant preconditioners for augmented Lagrangian optimization", *Comput. Optim. Appl.* (2008), citado de memória. Com `truehp = .true.`, H_L está disponível, mas o pré-condicionador a ignora.
- **H2: o piso θ = 10⁻¹⁰ estraga a escala.** Quando D_A domina, sᵀy − sᵀD_A s pode ser ≤ 0 e θ cai para 10⁻¹⁰. Aí, numa variável que não aparece em nenhuma restrição ativa, D_ii fica em 10⁻¹⁰, enquanto noutras fica da ordem de ρ, e o pré-condicionador fica com escala absurda. Isso combina com o que vimos nos problemas que pioraram: o Gencan preso com milhares de iterações e passos de 10⁻¹⁰. **Não medimos** quantas vezes θ cai no piso.

## 4. Variantes testadas

| Variante | Macro | Pré-condicionador |
|---|---|---|
| `ref` | (nenhuma) | P = Q + θI + diag(ρJᵀJ), o de referência |
| `semdiag` | `LSSIT_PRECOND_SEMDIAG` | P = Q + θI, igual ao modo comprimido |
| `nenhum` | `LSSIT_SEM_PRECOND` | P = I (CG puro) |

Num teste preliminar (com aceleração, 12 problemas) também testamos `pdiag += max(0, diag(H_L))`, aproveitando que H_L é explícita. Essa variante não está no `precond.patch`.

## 5. Como reproduzir

Pré-requisitos:
- Algencan 4.0.0 compilado pelo `Makefile` dele, com a HSL em `sources/hsl/` e a BLAS em `sources/blas/`;
- CUTEst e SIFDecode, com `CUTEST`, `SIFDECODE`, `MASTSIF` e `MYARCH` definidos;
- gfortran.

```bash
ALG=<...>/algencan-4.0.0/sources GCG=<...>/gencan-cg-standalone/sources \
ACEL=OFF PRECOND=semdiag ./compila.sh EG3
cd trab_EG3 && ulimit -s unlimited && ./algencan_cg | tail -30
```

`PRECOND` aceita `ref`, `semdiag` ou `nenhum`, e `ACEL` aceita `ON` ou `OFF`. O resumo no fim da saída traz `istop`, `f`, as iterações externas e internas e o tempo de parede.

## 6. Resultados

RESULTADOS_AQUI

## 7. O que pedimos para analisar

1. **H1:** o termo diag(ρJᵀJ) no `comphpre` foi pensado para `truehp = .false.`? Faz sentido usá-lo com a Hessiana explícita?
2. **H2:** o piso θ = 10⁻¹⁰ explica as pioras? Um teste direto seria contar, no EG3 e no LUKVLI5, as chamadas ao `comphpre` em que θ cai no piso, com e sem o termo.
3. **Qual pré-condicionador usar no Algencan-CG sem aceleração?** Opções:
   - (a) manter o de referência;
   - (b) `semdiag`, que dá o mesmo resultado de entregar a Hessiana montada;
   - (c) usar a diagonal verdadeira, diag(H_L) + diag(ρJᵀJ), disponível com `truehp = .true.`;
   - (d) não usar pré-condicionador;
   - (e) outra proposta.
4. Se a escolha mudar o `comphpre`, ela vale também para o modo secante (`truehp = .false.`), que é a próxima etapa do projeto?
