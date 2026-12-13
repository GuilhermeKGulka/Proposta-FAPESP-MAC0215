# Pré-condicionador do CG no Algencan com Gencan-CG

Este documento serve para que o orientador, ou um assistente trabalhando na máquina dele, aplique as mudanças no Algencan 4.0.0, reproduza os testes e analise uma questão sobre o pré-condicionador do Gencan-CG.

A questão é se o termo ρ·diag(JᵀJ) do `comphpre` deve ou não entrar no pré-condicionador quando a Hessiana do Lagrangiano é explícita (`truehp = .true.`).

## Arquivos deste diretório

| Arquivo | O que é |
|---|---|
| `algencan-cg.patch` | Algencan 4.0.0 → Algencan com o Gencan-CG no subproblema. Aplica-se sobre `algencan-4.0.0/sources/` com `patch -p1`. Altera `algencan/algencan.f90`, `algencan/feasgencan.f90`, `algencan/memev.f90` e `interfaces/cutest/algencanma-forcutest.f90`. |
| `precond.patch` | As variantes do pré-condicionador no `lssit.f90` do Gencan-CG de referência (`gencan-cg-standalone/sources/`), com `patch -p1` dentro desse diretório. |
| `compila.sh` | Copia os fontes originais, aplica os dois patches e compila um executável para um problema CUTEst, só CPU, sem HIP e sem CMake. |
| `codigos-base/` | Os dois códigos originais sobre os quais os patches se aplicam, exatamente como os usamos: `algencan-4.0.0/` (Algencan 4.0.0) e `gencan-cg-standalone/` (Gencan com CG). Sem a HSL, que tem licença própria (só o `Makefile` e o `README.hsl` originais de `sources/hsl/`), e sem objetos compilados. Os dois patches aplicam-se limpos sobre eles. |
| `roda_cpu.sh` | Roda a lista inteira na CPU (seção 5). |
| `compara.py` | Monta as tabelas e confere a rodada local contra a nossa (seção 5). |
| `dados/` | A nossa rodada (CSVs, lista dos 32 problemas, ambiente). |
| `codigo-gpu/` | O nosso código com CMake, CPU e GPU; só para a parte GPU (ver `LEIAME.md`). |
| `resultados.md` | Tabelas completas da comparação (seção 6). |
| `LEIAME.md` | Índice do pacote e passo a passo da reprodução. |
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

**Origem do termo** (conferida no código e na literatura):
- O termo está no `comphpre` do Gencan-CG de referência. Ele não agia nos usos anteriores, porque não havia J no `lssit`:
  - no Gencan isolado, m = p = 0;
  - na primeira versão do Algencan-CG, o `lssitini` recebia m = p = 0.
- Ele passou a agir quando o J foi passado ao `lssit`.
- O pré-condicionador é o H_P de Birgin & Martínez, COAP 39 (2008), §2, eqs. (6)–(7): D = Diag(ρJ_AᵀJ_A), σ_P = (y − Ds)ᵀs/sᵀs com piso de 10⁻¹⁰, e a correção BFGS. Nos experimentos desse artigo, os produtos são aproximados (quocientes incrementais ou quasi-Newton), sem a Hessiana verdadeira.
- Os Algencan 2.2.1 e 3.1.1 usavam esse mesmo pré-condicionador **por padrão com a Hessiana verdadeira**:
  - `hptype = 'TRUEHL'`/`'TRUEHP'` com `precond = 'QNCGNA'`/`'QNGN'`;
  - `pdiag` vem do J guardado na avaliação do gradiente (3.1.1: `algencan.f90:123-137`, `happrox.f90:210-308`, `evalal.f90:164-169`);
  - o SIOPT 18 (2008), §6, também descreve o uso de "Gencan with second derivatives and a CG-preconditioner".
- Não encontramos experimento publicado, com a Hessiana verdadeira, comparando o CG com e sem o termo.

## 3. Hipóteses (não verificadas)

- **H1: o termo foi pensado para o caso secante** (`truehp = .false.`), em que θ é a única estimativa de H_L. Com a Hessiana explícita, H_L está disponível, mas o pré-condicionador a ignora. **Revisão:** o termo nasceu no caso secante, mas o Algencan 2.x/3.x o usava também com a Hessiana verdadeira (seção 2). A pergunta deixa de ser "para que caso foi feito" e passa a ser "se ainda é a melhor escolha com ρ grande".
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

Para rodar a lista inteira e conferir contra a nossa rodada:

```bash
export ALG GCG
LIMITE=300 ./roda_cpu.sh dados/lista_precond.txt    # cpu.csv, retomavel
python3 compara.py dados cpu.csv                     # tabelas e conferencia
```

A CPU é determinística: cada execução deve repetir a nossa, com o mesmo `istop`, as mesmas iterações e o mesmo `f` dentro de 1e-8. Conferimos isso com o próprio pacote em EG3, AUG3DQP e HIMMELBJ, e as 9 execuções saíram iguais. A parte GPU e seus cuidados estão no `LEIAME.md`.

## 6. Resultados

Rodada de 11/12/2026 com 32 problemas CUTEst e as três variantes, sem aceleração.

- **Como foi feita:**
  - na CPU e na GPU (o produto e o CG na GPU, o `comphpre` sempre na CPU), uma execução de cada;
  - tudo em sequência, com limite de 300 s de parede;
  - máquina: Ryzen 9 7900 e Radeon RX 9070 XT.
- **Escolha dos problemas:** todos têm restrições. Vêm de rodadas anteriores sem aceleração, cobrindo nnz de 10³ a 5·10⁷, e incluem os problemas que pioraram.
- **Tabelas completas** (tempo, iterações internas e do CG): `resultados.md`.

**Status de término.** Contagem dos 32 problemas por variante: em quantos o Algencan termina com KKT (`istop` 0 ou 1), sem KKT ou por estouro do limite.

| Modo | Variante | KKT | sem KKT | estouro | tempo somado nos 18 em que as três chegam a KKT |
|---|---|---|---|---|---|
| CPU | `ref` | 21 | 9 | 2 | 356 s |
| CPU | `semdiag` | 21 | 11 | **0** | **209 s** |
| CPU | `nenhum` | 19 | 10 | 3 | 227 s |
| GPU | `ref` | 19 | 10 | 3 | 279 s |
| GPU | `semdiag` | **23** | 9 | **0** | **124 s** |
| GPU | `nenhum` | 20 | 10 | 2 | 417 s |

**Tempo contra a `ref`.** Só nos problemas em que a variante e a `ref` chegam a KKT. A média geométrica é de t/t_ref.

| Modo | Variante | problemas | mais rápida que a `ref` | média geométrica |
|---|---|---|---|---|
| CPU | `semdiag` | 20 | 10 | 0,80 |
| CPU | `nenhum` | 18 | 12 | 0,88 |
| GPU | `semdiag` | 19 | 12 | 0,76 |
| GPU | `nenhum` | 18 | 13 | 1,05 |

**Leitura:**

- **Tirar o termo (`semdiag`) é a melhor das três na soma.** É a única variante sem nenhum estouro, nos dois modos, e reduz o tempo somado em 40% na CPU e 55% na GPU. Os ganhos grandes estão nos casos com ρ grande:

  | Problema | `ref` (CPU) | `semdiag` (CPU) | Observação |
  |---|---|---|---|
  | EG3 | 97 s | 0,7 s | |
  | LUKVLI5 | 253 s | 2,1 s | sem KKT nas duas |
  | EIGENC2 | 33 s | 6,5 s | |
  | POLYGON | 16 s | 5,9 s | |
  | LIPPERT2 | 106 s | 44 s | sem KKT nas duas |
  | OPTCTRL6 | 105 s | 59 s | sem KKT nas duas |
  | CATENARY | estouro | 27 s | |
  | LCH | estouro | 2,5 s | |

- **O termo ajuda em alguns problemas.** STCQP1 (2,2 × 8,9 s na CPU), A5NSDSDM (0,34 × 0,76 s), ACOPR57 e NET3 (sem KKT em todas as variantes) e CHARDIS1 na CPU (1,1 × 10 s). Neste último, a GPU com `semdiag` leva 0,66 s, ou seja, é uma trajetória sensível, não um efeito sistemático.
- **Sem pré-condicionador (`nenhum`) é pior que as duas.** Tem estouros (NET3, LUKVLI17, DEGTRIDL), não chega a KKT no ZIGZAG e, na GPU, leva 218 s no C-RELOAD. O pré-condicionador ajuda; o problema está no termo diag(ρJᵀJ).
- **CPU e GPU contam a mesma história:** as iterações de cada variante são parecidas nos dois modos. As diferenças entre execuções da GPU não mudam a conclusão.
- **Problemas que terminam sem KKT em todas as variantes** (HIMMELBJ, NCVXQP1, TABLE3 e outros) também terminam assim nas rodadas anteriores sem aceleração. São difíceis para o Lagrangiano aumentado puro com CG, independentemente do pré-condicionador.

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
