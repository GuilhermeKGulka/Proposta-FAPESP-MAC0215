# Pré-condicionador do CG no Algencan com Gencan-CG

Este documento serve para que o orientador, ou um assistente trabalhando na máquina dele, aplique as mudanças no Algencan 4.0.0, reproduza os testes e analise uma questão sobre o pré-condicionador do Gencan-CG.

A questão é se o termo ρ·diag(JᵀJ) do `comphpre` deve ou não entrar no pré-condicionador quando a Hessiana do Lagrangiano é explícita (`truehp = .true.`).

## Arquivos deste diretório

| Arquivo | O que é |
|---|---|
| `algencan-cg.patch` | Algencan 4.0.0 → Algencan com o Gencan-CG no subproblema. Aplica-se sobre `algencan-4.0.0/sources/` com `patch -p1`. Altera `algencan/algencan.f90`, `algencan/feasgencan.f90`, `algencan/memev.f90` e `interfaces/cutest/algencanma-forcutest.f90`. |
| `precond.patch` | As variantes do pré-condicionador no `lssit.f90` do Gencan-CG de referência (`gencan-cg-standalone/sources/`), com `patch -p1` dentro desse diretório. |
| `compila.sh` | Copia os fontes originais, aplica os dois patches e compila um executável para um problema CUTEst, só CPU, sem HIP e sem CMake. |
| `codigos-base.tar.gz` | Os dois códigos originais sobre os quais os patches se aplicam, exatamente como os usamos: `algencan-4.0.0/` (Algencan 4.0.0) e `gencan-cg-standalone/` (Gencan com CG). Sem a HSL, que tem licença própria (só o `Makefile` e o `README.hsl` originais de `sources/hsl/`), e sem objetos compilados. Os dois patches aplicam-se limpos sobre ele. |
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
- **`evalhal` e `evalhsqf` não montam H_L + ρJᵀJ.** Eles devolvem só H_L e passam ao `lssit` o J escalado das restrições ativas e o ρ, com `compressed = .false.`. O produto fica H_L v + ρ Jᵀ(J v), feito pelo `computetruehv` de referência.
- **Driver CUTEst.** `hlnnzmax = nnz(H_L)` (no original é `huge(1)`), o tempo de parede e, sob `GENCAN_TIMING`, o `medicao.txt`.

## 2. O que observamos

Com o J passado ao `lssit`, o `comphpre` usa P = Q + θI + diag(ρJᵀJ), com θ = sᵀ(y − diag(ρJᵀJ)s)/sᵀs e piso 10⁻¹⁰.

Na primeira versão do Algencan-CG, que montava H_L + ρJᵀJ, não havia J no `lssit`. O pré-condicionador era então P = Q + θI, com θ = sᵀy/sᵀs, igual à variante `semdiag` abaixo.

Ao deixar de montar JᵀJ, alguns problemas ficaram muito mais lentos ou passaram a estourar o limite de tempo: EG3, LUKVLI5, LCH e LUKVLI17. Num controle, retirar só o termo diag(ρJᵀJ) os recuperou, exceto o LUKVLI17, que só voltou a convergir com diag(H_L) no pré-condicionador.

## 3. Hipóteses (não verificadas)

- **H1: o termo foi pensado para o caso secante** (`truehp = .false.`), em que θ é a única estimativa de H_L. Com a Hessiana explícita, H_L está disponível, mas o pré-condicionador a ignora.
- **H2: o piso θ = 10⁻¹⁰ estraga a escala.** Quando diag(ρJᵀJ) domina, sᵀy − sᵀ diag(ρJᵀJ) s pode ser ≤ 0 e θ cai para 10⁻¹⁰. Aí, numa variável que não aparece em nenhuma restrição ativa, a diagonal fica em 10⁻¹⁰, enquanto noutras fica da ordem de ρ. Isso combina com o que vimos nos problemas que pioraram: o Gencan preso com milhares de iterações e passos de 10⁻¹⁰. **Não medimos** quantas vezes θ cai no piso.

## 4. Variantes testadas

| Variante | Macro | Pré-condicionador |
|---|---|---|
| `ref` | (nenhuma) | P = Q + θI + diag(ρJᵀJ), o de referência |
| `semdiag` | `LSSIT_PRECOND_SEMDIAG` | P = Q + θI, o mesmo de quando JᵀJ era montado |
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
   - (b) `semdiag`;
   - (c) usar a diagonal verdadeira, diag(H_L) + diag(ρJᵀJ), disponível com `truehp = .true.`;
   - (d) não usar pré-condicionador;
   - (e) outra proposta.
4. Se a escolha mudar o `comphpre`, ela vale também para `truehp = .false.`, que é a próxima etapa do projeto?
