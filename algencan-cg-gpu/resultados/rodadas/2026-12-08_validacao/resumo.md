# Algencan-CG — validacao

Tempos em segundos (tempo de parede da chamada ao algencan). MA57 = tabela publicada (Algencan 4.0 com aceleracao Newton-KKT; outra maquina, limite de 10 min de CPU).

| Problema | n | m | istop | outit | innit | CPU t | GPU t | speedup | CPU x GPU | MA57 SC | MA57 t | x MA57 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| QCNEW | 7 | 3 | 0 | 1 | 1 | 0.000 | 0.000 | 1.16 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 4.4e-11 |
| EQC | 7 | 3 | 0 | 1 | 1 | 0.000 | 0.000 | 0.86 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 4.3e-11 |
| HS48 | 5 | 2 | 0 | 1 | 2 | 0.000 | 0.112 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 6.3e-26 |
| EXTRASIM | 2 | 1 | 0 | 1 | 1 | 0.000 | 0.112 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS21 | 2 | 1 | 0 | 1 | 1 | 0.000 | 0.113 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS51 | 5 | 3 | 0 | 1 | 1 | 0.000 | 0.112 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 2.6e-24 |
| HS28 | 3 | 1 | 0 | 1 | 1 | 0.000 | 0.110 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 1.4e-23 |
| HS21MOD | 7 | 1 | 0 | 1 | 1 | 0.000 | 0.115 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS30 | 3 | 1 | 0 | 1 | 1 | 0.000 | 0.111 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS35MOD | 2 | 1 | 0 | 1 | 1 | 0.000 | 0.110 | 0.00 | ok (identicos) | 0 | 0.001 | mesmo status, df rel 1.1e-15 |
| HIMMELP4 | 2 | 3 | 0 | 1 | 1 | 0.000 | 0.116 | 0.00 | ok (identicos) | 0 | 0.002 | mesmo status, df rel 7.4e-09 |
| HIMMELP3 | 2 | 2 | 0 | 1 | 1 | 0.000 | 0.115 | 0.00 | ok (identicos) | 0 | 0.002 | mesmo status, df rel 7.4e-09 |
| HYDROELM | 503 | 1008 | 2 | 7 | 8754 | 1.483 | 15.150 | 0.10 | FORA DA TOLERANCIA (df=5.6e-03, dc=9.4e-12, dn=1.0e-03) | 1 | 2.262 | status difere (SC 1/istop 2), df rel 2.7e-02 |
| PRIMAL2 | 649 | 96 | 0 | 4 | 67 | 0.438 | 0.539 | 0.81 | ok (identicos) | 1 | 0.617 | mesmo status, df rel 3.0e-13 |
| TABLE8 | 1271 | 72 | 0 | 6 | 12 | 0.080 | 0.198 | 0.40 | ok (identicos) | 1 | 0.290 | mesmo status, df rel 7.2e-12 |
| LISWET11 | - | - | - | - | - | timeout | timeout | - | - | 1 | 2.614 | - |
| LISWET7 | - | - | - | - | - | timeout | timeout | - | - | 1 | 1.146 | - |
| BRIDGEND | - | - | - | - | - | timeout | timeout | - | - | 1 | 1.547 | - |
| OPTCTRL6 | 4499 | 3000 | 2 | 11 | 161 | 34.199 | 30.191 | 1.13 | FORA DA TOLERANCIA (df=2.9e-07, dc=9.7e-09, dn=4.0e-07) | 1 | 0.572 | status difere (SC 1/istop 2), df rel 7.6e-08 |
| SOSQP2 | 5000 | 2501 | 0 | 18 | 333 | 163.135 | 57.967 | 2.81 | ok (outiter 17/18, totiter 298/333, fcnt 459/517, gcnt 317/353, ccnt 508/568, jcnt 330/367, hcnt 265/291) | 1 | 1.865 | mesmo status, df rel 3.7e-13 |
| ORTHRGDS | 5003 | 2500 | 0 | 15 | 55 | 0.152 | 0.285 | 0.53 | ok (outiter 14/15, totiter 57/55, fcnt 93/101, gcnt 72/71, ccnt 121/131, hcnt 57/55) | 1 | 0.734 | mesmo status, df rel 1.9e-10 |
| DTOC1NC | 5994 | 3996 | 0 | 5 | 28 | 0.239 | 0.264 | 0.91 | ok (totiter 31/28, fcnt 67/49, gcnt 37/34, ccnt 77/59, jcnt 42/39, hcnt 31/28) | 1 | 0.787 | mesmo status, df rel 8.4e-11 |
