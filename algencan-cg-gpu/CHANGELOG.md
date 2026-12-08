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
