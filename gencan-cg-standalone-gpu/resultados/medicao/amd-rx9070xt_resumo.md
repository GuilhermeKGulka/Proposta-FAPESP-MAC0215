# Medição justa CPU × GPU — amd-rx9070xt

```
data: 2026-11-26T15:32:47-03:00
commit: 3777bc7 
cpu: AMD Ryzen 9 7900 12-Core Processor
governador: performance
memoria: 30 GB
gfortran: GNU Fortran (GCC) 16.2.1 20260819 (Red Hat 16.2.1-2)
hipcc: HIP version: 7.1.52802-9999 clang version 20.0.0.rocm Target: x86_64-redhat-linux-gnu 
GPU[0]		: Card Series: 		AMD Radeon RX 9070 XT
GPU[1]		: Card Series: 		AMD Ryzen 9 7900 12-Core Processor
preset: amd-medicao, REPS=5, REPS_LONGO=3 (aquecimento > 300s), LIMITE=3600s
# 26/11/2026 ~18:50: execucao interrompida; a partir daqui REPS=1 sem aquecimento
```

Tempos em segundos (tempo de parede), uma execução por modo (a primeira repetição; sem aquecimento, ver MEDICAO §5). `nnz` = não nulos da Hessiana cheia. Speedup = `t_solve` CPU / GPU; "sem init" desconta a criação do contexto da GPU. Validação com tolerância 1e-8.

## A: sem caixa, nnz >= 1e5

| Problema | n | nnz | CPU t_solve | GPU t_solve | speedup | sem init | t_cg/it CPU (ms) | t_cg/it GPU (ms) | reps | situação |
|---|---|---|---|---|---|---|---|---|---|---|
| SPARSINE | 5000 | 154108 | 922.204 | 215.421 | 4.28 | 4.28 | 0.1876 | 0.0473 | 1/1 | ok (iter 2903/2809) |
| NCB20B | 5000 | 194620 | 0.773 | 0.580 | 1.33 | 1.61 | 0.1994 | 0.0826 | 1/1 | ok (iter 21/23) |
| NCB20 | 5010 | 194632 | 0.501 | 0.611 | 0.82 | 0.98 | 0.2120 | 0.1303 | 1/1 | FORA DA TOLERANCIA |
| CURLY10 | 10000 | 209890 | 24.638 | 5.584 | 4.41 | 4.49 | 0.2438 | 0.0537 | 1/1 | nao convergiu (istop 8/8) |
| SCURLY10 | - | - | > 3600 (limite) | - | - | - | - | - | 0/0 | estourou o limite (CPU) |

## B: com caixa, n >= 1e4

| Problema | n | nnz | CPU t_solve | GPU t_solve | speedup | sem init | t_cg/it CPU (ms) | t_cg/it GPU (ms) | reps | situação |
|---|---|---|---|---|---|---|---|---|---|---|
| JNLBRNGA | 10000 | 48804 | 0.147 | 0.264 | 0.56 | 0.88 | 0.0711 | 0.0813 | 1/1 | ok |
| JNLBRNGB | 10000 | 48804 | 0.392 | 0.457 | 0.86 | 1.10 | 0.0795 | 0.0709 | 1/1 | ok |
| OBSTCLBM | 10000 | 48804 | 0.076 | 0.193 | 0.39 | 0.80 | 0.0901 | 0.1283 | 1/1 | ok |
| OBSTCLBU | 10000 | 48804 | 0.129 | 0.252 | 0.51 | 0.84 | 0.0817 | 0.1094 | 1/1 | ok |
| OBSTCLAL | 10000 | 48804 | 0.139 | 0.283 | 0.49 | 0.76 | 0.0537 | 0.0814 | 1/1 | ok |
| OBSTCLBL | 10000 | 48804 | 0.169 | 0.298 | 0.57 | 0.84 | 0.0938 | 0.1276 | 1/1 | ok |
| OBSTCLAE | 10000 | 48804 | 0.170 | 0.307 | 0.55 | 0.84 | 0.0579 | 0.0790 | 1/1 | ok |
| JNLBRNG2 | 10000 | 49600 | 0.287 | 0.393 | 0.73 | 0.98 | 0.0703 | 0.0708 | 1/1 | ok |
| NCVXBQP3 | 10000 | 69968 | 0.019 | 0.139 | 0.13 | 0.44 | 0.0189 | 0.3288 | 1/1 | ok |
| NCVXBQP2 | 10000 | 69968 | 0.027 | 0.148 | 0.18 | 0.51 | 0.0159 | 0.3417 | 1/1 | ok |
| DEGDIAG | 100001 | 100001 | 0.016 | 0.134 | 0.12 | 0.45 | 3.2130 | 17.0496 | 1/1 | ok |
| DEGTRID | 100001 | 300001 | 1.113 | 0.319 | 3.49 | 4.97 | 1.1070 | 0.1854 | 1/1 | ok |
| DEGTRID2 | 100001 | 300001 | 0.027 | 0.164 | 0.17 | 0.50 | 1.6192 | 5.4782 | 1/1 | ok |
| NCVXBQP1 | 50000 | 349968 | 0.017 | 0.133 | 0.13 | 0.47 | 1.6942 | 14.7943 | 1/1 | ok |
| CYCLOOCTLS | 30000 | 450000 | 6.028 | 2.845 | 2.12 | 2.19 | 0.7522 | 0.1128 | 1/1 | ok (iter 143/156) |
| WALL50 | 37311 | 679175 | 486.879 | 62.121 | 7.84 | 7.85 | 0.5409 | 0.0687 | 1/1 | nao convergiu (istop 8/8) |
| CVXBQP1 | 100000 | 699968 | 0.041 | 0.161 | 0.26 | 0.66 | 1.7933 | 4.4400 | 1/1 | ok |
| ODNAMUR | 11130 | 18760460 | 449.112 | 89.818 | 5.00 | 5.01 | 4.4141 | 0.1426 | 1/1 | ok (iter 283/257) |

## C: escalonados

| Problema | n | nnz | CPU t_solve | GPU t_solve | speedup | sem init | t_cg/it CPU (ms) | t_cg/it GPU (ms) | reps | situação |
|---|---|---|---|---|---|---|---|---|---|---|
| POWER:N=316 | 316 | 99856 | 0.030 | 0.146 | 0.20 | 0.59 | 0.1189 | 0.2088 | 1/1 | ok |
| CURLY20:N=2500 | 2500 | 102080 | 2.977 | 1.640 | 1.82 | 1.94 | 0.1024 | 0.0517 | 1/1 | nao convergiu (istop 8/8) |
| POWER:N=1000 | 1000 | 1000000 | 0.440 | 0.305 | 1.44 | 2.12 | 1.1517 | 0.2014 | 1/1 | ok |
| CURLY20:N=25000 | 25000 | 1024580 | 254.370 | 19.192 | 13.25 | 13.32 | 1.0066 | 0.0731 | 1/1 | nao convergiu (istop 8/8) |
| POWER:N=3162 | 3162 | 9998244 | 7.453 | 2.802 | 2.66 | 2.76 | 11.5487 | 0.3803 | 1/1 | ok |
| CURLY20:N=250000 | 250000 | 10249580 | > 3600 (limite) | 826.893 | > 4.35 | - | - | 0.4079 | 0/1 | estourou o limite (CPU) |

## Execuções que estouraram o limite de 1 h

| Conjunto | Problema | nnz | CPU | GPU |
|---|---|---|---|---|
| C | CURLY20:N=250000 | 10249580 | > 3600 s | 826.9 s |
| A | SCURLY10 | - | > 3600 s | - s |

## Decomposição do tempo da GPU

`t_prep` líquido = `t_prep − t_init`; resto = avaliações do CUTEst, `comphpre`, busca linear.

| Conjunto | Problema | nnz | t_init | t_prep líquido | t_cg | resto | mem. alocada (MB) |
|---|---|---|---|---|---|---|---|
| A | SPARSINE | 154108 | 0.103 | 0.944 | 206.379 | 7.996 | 3.8 |
| A | NCB20B | 194620 | 0.100 | 0.012 | 0.284 | 0.184 | 4.5 |
| A | NCB20 | 194632 | 0.100 | 0.025 | 0.077 | 0.409 | 4.5 |
| A | CURLY10 | 209890 | 0.099 | 0.010 | 5.412 | 0.063 | 5.6 |
| B | JNLBRNGA | 48804 | 0.097 | 0.013 | 0.098 | 0.057 | 2.5 |
| B | JNLBRNGB | 48804 | 0.100 | 0.009 | 0.306 | 0.042 | 2.5 |
| B | OBSTCLAE | 48804 | 0.105 | 0.016 | 0.122 | 0.065 | 2.5 |
| B | OBSTCLAL | 48804 | 0.099 | 0.015 | 0.103 | 0.065 | 2.5 |
| B | OBSTCLBL | 48804 | 0.098 | 0.029 | 0.055 | 0.116 | 2.5 |
| B | OBSTCLBM | 48804 | 0.098 | 0.012 | 0.039 | 0.044 | 2.5 |
| B | OBSTCLBU | 48804 | 0.098 | 0.020 | 0.055 | 0.079 | 2.5 |
| B | JNLBRNG2 | 49600 | 0.100 | 0.010 | 0.239 | 0.045 | 2.5 |
| B | NCVXBQP2 | 69968 | 0.094 | 0.009 | 0.024 | 0.020 | 2.9 |
| B | NCVXBQP3 | 69968 | 0.096 | 0.008 | 0.021 | 0.013 | 2.9 |
| B | DEGDIAG | 100001 | 0.098 | 0.004 | 0.017 | 0.014 | 17.2 |
| B | DEGTRID | 300001 | 0.095 | 0.007 | 0.181 | 0.037 | 21.0 |
| B | DEGTRID2 | 300001 | 0.110 | 0.007 | 0.022 | 0.025 | 21.0 |
| B | NCVXBQP1 | 349968 | 0.096 | 0.005 | 0.015 | 0.017 | 14.4 |
| B | CYCLOOCTLS | 450000 | 0.097 | 0.096 | 1.504 | 1.148 | 13.2 |
| B | WALL50 | 679175 | 0.099 | 1.399 | 53.344 | 7.279 | 18.7 |
| B | CVXBQP1 | 699968 | 0.098 | 0.008 | 0.018 | 0.037 | 28.7 |
| B | ODNAMUR | 18760460 | 0.146 | 10.388 | 11.263 | 68.021 | 359.6 |
| C | POWER:N=316 | 99856 | 0.096 | 0.005 | 0.035 | 0.010 | 2.0 |
| C | CURLY20:N=2500 | 102080 | 0.102 | 0.010 | 1.474 | 0.054 | 2.4 |
| C | POWER:N=1000 | 1000000 | 0.098 | 0.032 | 0.054 | 0.121 | 19.3 |
| C | CURLY20:N=25000 | 1024580 | 0.097 | 0.025 | 18.436 | 0.634 | 23.4 |
| C | POWER:N=3162 | 9998244 | 0.101 | 0.210 | 0.170 | 2.321 | 191.2 |
| C | CURLY20:N=250000 | 10249580 | 0.103 | 0.129 | 820.555 | 6.106 | 233.7 |
