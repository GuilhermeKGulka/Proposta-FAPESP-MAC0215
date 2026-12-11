# Algencan-CG — amd-rx9070xt

Tempos em segundos (tempo de parede da chamada ao algencan). MA57 = tabela publicada (Algencan 4.0 com aceleracao Newton-KKT; outra maquina, limite de 10 min de CPU).

| Problema | n | m | istop | outit | innit | CPU t | GPU t | speedup | CPU x GPU | MA57 SC | MA57 t | x MA57 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| QCNEW | 7 | 3 | 0 | 1 | 1 | - | 0.000 | - | - | 0 | 0.001 | mesmo status, df rel 4.4e-11 |
| EQC | 7 | 3 | 0 | 1 | 1 | - | 0.000 | - | - | 0 | 0.001 | mesmo status, df rel 4.3e-11 |
| HS48 | 5 | 2 | 0 | 1 | 2 | - | 0.116 | - | - | 0 | 0.001 | mesmo status, df rel 6.3e-26 |
| EXTRASIM | 2 | 1 | 0 | 1 | 1 | - | 0.115 | - | - | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS21 | 2 | 1 | 0 | 1 | 1 | - | 0.115 | - | - | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS51 | 5 | 3 | 0 | 1 | 1 | - | 0.115 | - | - | 0 | 0.001 | mesmo status, df rel 2.6e-24 |
| HS28 | 3 | 1 | 0 | 1 | 1 | - | 0.113 | - | - | 0 | 0.001 | mesmo status, df rel 1.4e-23 |
| HS21MOD | 7 | 1 | 0 | 1 | 1 | - | 0.108 | - | - | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS30 | 3 | 1 | 0 | 1 | 1 | - | 0.112 | - | - | 0 | 0.001 | mesmo status, df rel 0.0e+00 |
| HS35MOD | 2 | 1 | 0 | 1 | 1 | - | 0.113 | - | - | 0 | 0.001 | mesmo status, df rel 1.1e-15 |
| HIMMELP4 | 2 | 3 | 0 | 1 | 1 | - | 0.109 | - | - | 0 | 0.002 | mesmo status, df rel 7.4e-09 |
| HIMMELP3 | 2 | 2 | 0 | 1 | 1 | - | 0.109 | - | - | 0 | 0.002 | mesmo status, df rel 7.4e-09 |
| QC | 7 | 4 | 0 | 1 | 1 | - | 0.112 | - | - | 0 | 0.002 | mesmo status, df rel 2.1e-11 |
| HS268 | 5 | 5 | 0 | 5 | 6 | - | 0.118 | - | - | 1 | 0.002 | mesmo status, df rel 0.0e+00 |
| S268 | 5 | 5 | 0 | 5 | 6 | - | 0.114 | - | - | 1 | 0.002 | mesmo status, df rel 0.0e+00 |
| TAME | 2 | 1 | 0 | 1 | 1 | - | 0.000 | - | - | 0 | 0.002 | mesmo status, df rel 0.0e+00 |
| HIMMELP2 | 2 | 1 | 0 | 2 | 7 | - | 0.112 | - | - | 1 | 0.003 | mesmo status, df rel 7.6e-09 |
| HS9 | 2 | 1 | 0 | 2 | 3 | - | 0.110 | - | - | 0 | 0.003 | mesmo status, df rel 2.1e-13 |
| FCCU | 19 | 8 | 0 | 3 | 11 | - | 0.123 | - | - | 1 | 0.003 | mesmo status, df rel 4.8e-11 |
| HIMMELP5 | 2 | 3 | 0 | 1 | 4 | - | 0.116 | - | - | 0 | 0.003 | mesmo status, df rel 7.4e-09 |
| SUPERSIM | 2 | 2 | 0 | 2 | 4 | - | 0.111 | - | - | 0 | 0.003 | mesmo status, df rel 1.1e-16 |
| HS35 | 3 | 1 | 0 | 3 | 6 | - | 0.113 | - | - | 1 | 0.003 | mesmo status, df rel 1.4e-09 |
| HS32 | 3 | 2 | 0 | 4 | 6 | - | 0.113 | - | - | 1 | 0.003 | mesmo status, df rel 4.6e-10 |
| EIGMAXA | 101 | 101 | 0 | 6 | 15 | - | 0.177 | - | - | 0 | 0.003 | mesmo status, df rel 0.0e+00 |
| HIMMELP6 | 2 | 5 | 0 | 1 | 4 | - | 0.112 | - | - | 0 | 0.003 | mesmo status, df rel 7.4e-09 |
| HS35I | 3 | 1 | 0 | 3 | 6 | - | 0.115 | - | - | 1 | 0.003 | mesmo status, df rel 1.4e-09 |
| SIMPLLPB | 2 | 3 | 0 | 2 | 3 | - | 0.117 | - | - | 0 | 0.003 | mesmo status, df rel 2.0e-16 |
| SIMPLLPA | 2 | 2 | 0 | 2 | 3 | - | 0.111 | - | - | 0 | 0.004 | mesmo status, df rel 0.0e+00 |
| DEMYMALO | 3 | 3 | 0 | 4 | 9 | - | 0.117 | - | - | 1 | 0.004 | mesmo status, df rel 1.4e-12 |
| HS33 | 3 | 2 | 0 | 3 | 8 | - | 0.113 | - | - | 1 | 0.004 | mesmo status, df rel 2.3e-10 |
| MAKELA4 | 21 | 40 | 0 | 2 | 4 | - | 0.111 | - | - | 0 | 0.004 | mesmo status, df rel 7.4e-13 |
| GIGOMEZ1 | 3 | 3 | 0 | 5 | 13 | - | 0.118 | - | - | 1 | 0.004 | mesmo status, df rel 6.4e-11 |
| LSQFIT | 2 | 1 | 0 | 5 | 9 | - | 0.117 | - | - | 1 | 0.004 | mesmo status, df rel 6.0e-12 |
| ZY2 | 3 | 2 | 0 | 3 | 8 | - | 0.112 | - | - | 1 | 0.004 | mesmo status, df rel 5.4e-13 |
| POLAK2 | 11 | 2 | 0 | 4 | 8 | - | 0.115 | - | - | 1 | 0.004 | mesmo status, df rel 6.1e-12 |
| GENHS28 | 10 | 8 | 0 | 8 | 15 | - | 0.125 | - | - | 1 | 0.004 | mesmo status, df rel 6.2e-09 |
| HS37 | 3 | 2 | 0 | 3 | 9 | - | 0.116 | - | - | 1 | 0.004 | mesmo status, df rel 9.3e-14 |
| HS62 | 3 | 1 | 0 | 4 | 12 | - | 0.115 | - | - | 1 | 0.004 | mesmo status, df rel 1.0e-10 |
| HS55 | 6 | 6 | 0 | 2 | 9 | - | 0.112 | - | - | 0 | 0.004 | mesmo status, df rel 1.6e-14 |
| POLAK1 | 3 | 2 | 0 | 2 | 8 | - | 0.113 | - | - | 0 | 0.004 | mesmo status, df rel 1.8e-09 |
| S365 | 7 | 5 | 0 | 4 | 13 | - | 0.119 | - | - | 1 | 0.004 | mesmo status, df rel 0.0e+00 |
| S316-322 | 2 | 1 | 0 | 5 | 12 | - | 0.115 | - | - | 1 | 0.004 | mesmo status, df rel 1.1e-09 |
| HS44 | 4 | 6 | 0 | 4 | 13 | - | 0.122 | - | - | 1 | 0.004 | mesmo status, df rel 1.1e-13 |
| ALSOTAME | 2 | 1 | 6 | 21 | 2 | - | 0.117 | - | - | 1 | 0.004 | status difere (SC 1/istop 6), df rel 7.5e-02 |
| HUBFIT | 2 | 1 | 0 | 4 | 10 | - | 0.117 | - | - | 1 | 0.004 | mesmo status, df rel 2.9e-10 |
| HS56 | 7 | 4 | 0 | 4 | 12 | - | 0.120 | - | - | 1 | 0.005 | mesmo status, df rel 4.1e-09 |
| HS83 | 5 | 6 | 0 | 4 | 19 | - | 0.120 | - | - | 1 | 0.005 | mesmo status, df rel 1.9e-11 |
| HS76I | 4 | 3 | 0 | 4 | 10 | - | 0.128 | - | - | 1 | 0.005 | mesmo status, df rel 1.2e-12 |
| HS31 | 3 | 1 | 0 | 2 | 11 | - | 0.120 | - | - | 0 | 0.005 | mesmo status, df rel 9.2e-13 |
| HS44NEW | 4 | 6 | 0 | 4 | 12 | - | 0.116 | - | - | 1 | 0.005 | mesmo status, df rel 1.1e-13 |
| HS50 | 5 | 3 | 0 | 3 | 9 | - | 0.116 | - | - | 1 | 0.005 | mesmo status, df rel 1.2e-22 |
| HS76 | 4 | 3 | 0 | 4 | 10 | - | 0.116 | - | - | 1 | 0.005 | mesmo status, df rel 1.2e-12 |
| PORTFL6 | 12 | 1 | 0 | 4 | 10 | - | 0.125 | - | - | 1 | 0.005 | mesmo status, df rel 1.1e-12 |
| MATRIX2 | 6 | 2 | 0 | 4 | 8 | - | 0.111 | - | - | 1 | 0.005 | mesmo status, df rel 0.0e+00 |
| HS16 | 2 | 2 | 0 | 5 | 15 | - | 0.115 | - | - | 1 | 0.005 | mesmo status, df rel 4.5e-10 |
| HS18 | 2 | 2 | 0 | 3 | 14 | - | 0.119 | - | - | 1 | 0.005 | mesmo status, df rel 1.4e-11 |
| HS24 | 2 | 3 | 0 | 4 | 18 | - | 0.121 | - | - | 1 | 0.005 | mesmo status, df rel 8.4e-08 |
| ZECEVIC4 | 2 | 2 | 0 | 3 | 11 | - | 0.119 | - | - | 1 | 0.005 | mesmo status, df rel 2.1e-10 |
| HS60 | 3 | 1 | 0 | 6 | 12 | - | 0.117 | - | - | 1 | 0.005 | mesmo status, df rel 4.2e-11 |
| BT12 | 5 | 3 | 0 | 5 | 11 | - | 0.114 | - | - | 1 | 0.005 | mesmo status, df rel 3.8e-10 |
| HS36 | 3 | 1 | 0 | 2 | 10 | - | 0.114 | - | - | 0 | 0.005 | mesmo status, df rel 0.0e+00 |
| HONG | 4 | 1 | 0 | 6 | 13 | - | 0.124 | - | - | 1 | 0.005 | mesmo status, df rel 1.0e-08 |
| PORTFL2 | 12 | 1 | 0 | 4 | 11 | - | 0.126 | - | - | 1 | 0.005 | mesmo status, df rel 6.6e-14 |
| BT5 | 3 | 2 | 0 | 4 | 16 | - | 0.120 | - | - | 1 | 0.005 | mesmo status, df rel 4.1e-13 |
| HS12 | 2 | 1 | 0 | 3 | 15 | - | 0.123 | - | - | 1 | 0.005 | mesmo status, df rel 1.7e-11 |
| HS57 | 2 | 1 | 0 | 6 | 18 | - | 0.115 | - | - | 1 | 0.005 | mesmo status, df rel 6.2e-12 |
| HS42 | 4 | 2 | 0 | 5 | 15 | - | 0.125 | - | - | 1 | 0.005 | mesmo status, df rel 2.0e-10 |
| LSNNODOC | 5 | 4 | 0 | 2 | 11 | - | 0.113 | - | - | 0 | 0.005 | mesmo status, df rel 0.0e+00 |
| HS63 | 3 | 2 | 0 | 4 | 16 | - | 0.124 | - | - | 1 | 0.005 | mesmo status, df rel 1.8e-15 |
| LIN | 4 | 2 | 0 | 3 | 17 | - | 0.117 | - | - | 0 | 0.005 | mesmo status, df rel 1.6e-12 |
| MAKELA1 | 3 | 2 | 0 | 5 | 16 | - | 0.117 | - | - | 1 | 0.005 | mesmo status, df rel 2.9e-11 |
| MARATOS | 2 | 1 | 0 | 6 | 12 | - | 0.113 | - | - | 1 | 0.005 | mesmo status, df rel 5.7e-11 |
| ZECEVIC2 | 2 | 2 | 0 | 2 | 5 | - | 0.111 | - | - | 0 | 0.005 | mesmo status, df rel 1.7e-15 |
| HS80 | 5 | 3 | 0 | 6 | 13 | - | 0.119 | - | - | 1 | 0.005 | mesmo status, df rel 3.5e-10 |
| PORTFL3 | 12 | 1 | 0 | 4 | 11 | - | 0.117 | - | - | 1 | 0.006 | mesmo status, df rel 3.3e-12 |
| HS96 | 6 | 4 | 0 | 3 | 24 | - | 0.122 | - | - | 0 | 0.006 | mesmo status, df rel 0.0e+00 |
| PORTFL1 | 12 | 1 | 0 | 5 | 12 | - | 0.118 | - | - | 1 | 0.006 | mesmo status, df rel 5.7e-13 |
| HS59 | 2 | 3 | 0 | 3 | 14 | - | 0.119 | - | - | 1 | 0.006 | mesmo status, df rel 0.0e+00 |
| HS27 | 3 | 1 | 0 | 5 | 14 | - | 0.121 | - | - | 1 | 0.006 | mesmo status, df rel 2.0e-11 |
| HS29 | 3 | 1 | 0 | 3 | 15 | - | 0.118 | - | - | 1 | 0.006 | mesmo status, df rel 1.1e-10 |
| ORTHREGB | 27 | 6 | 0 | 7 | 10 | - | 0.124 | - | - | 1 | 0.006 | mesmo status, df rel 1.3e-19 |
| HS95 | 6 | 4 | 0 | 3 | 24 | - | 0.125 | - | - | 0 | 0.006 | mesmo status, df rel 0.0e+00 |
| AVGASB | 8 | 10 | 0 | 7 | 19 | - | 0.125 | - | - | 1 | 0.006 | mesmo status, df rel 3.5e-10 |
| ODFITS | 10 | 6 | 0 | 8 | 17 | - | 0.124 | - | - | 1 | 0.006 | mesmo status, df rel 4.3e-10 |
| HS20 | 2 | 3 | 0 | 5 | 12 | - | 0.117 | - | - | 1 | 0.006 | mesmo status, df rel 3.1e-11 |
| PORTFL4 | 12 | 1 | 0 | 4 | 10 | - | 0.117 | - | - | 1 | 0.006 | mesmo status, df rel 1.4e-12 |
| PENTAGON | 6 | 15 | 0 | 4 | 36 | - | 0.137 | - | - | 1 | 0.006 | mesmo status, df rel 9.7e-06 |
| HS41 | 4 | 1 | 0 | 7 | 17 | - | 0.121 | - | - | 1 | 0.006 | mesmo status, df rel 5.7e-11 |
| MIFFLIN1 | 3 | 2 | 0 | 3 | 12 | - | 0.121 | - | - | 1 | 0.006 | mesmo status, df rel 5.6e-12 |
| FLT | 2 | 2 | 0 | 3 | 14 | - | 0.122 | - | - | 1 | 0.006 | mesmo status, df rel 0.0e+00 |
| HS17 | 2 | 2 | 0 | 4 | 20 | - | 0.120 | - | - | 1 | 0.006 | mesmo status, df rel 8.0e-10 |
| HS93 | 6 | 2 | 0 | 6 | 36 | - | 0.133 | - | - | 1 | 0.006 | mesmo status, df rel 4.5e-09 |
| HAIFAS | 13 | 9 | 0 | 4 | 21 | - | 0.144 | - | - | 1 | 0.007 | mesmo status, df rel 2.5e-10 |
| HS66 | 3 | 2 | 0 | 4 | 17 | - | 0.122 | - | - | 1 | 0.007 | mesmo status, df rel 9.2e-11 |
| KIWCRESC | 3 | 2 | 0 | 6 | 20 | - | 0.119 | - | - | 1 | 0.007 | mesmo status, df rel 4.4e-09 |
| HS40 | 4 | 3 | 0 | 9 | 17 | - | 0.119 | - | - | 1 | 0.007 | mesmo status, df rel 5.6e-09 |
| LOADBAL | 31 | 31 | 0 | 3 | 22 | - | 0.131 | - | - | 1 | 0.007 | mesmo status, df rel 1.9e-12 |
| MAKELA3 | 21 | 20 | 0 | 3 | 8 | - | 0.117 | - | - | 0 | 0.007 | mesmo status, df rel 7.2e-10 |
| MWRIGHT | 5 | 3 | 0 | 9 | 39 | - | 0.139 | - | - | 1 | 0.007 | mesmo status, df rel 6.6e-01 |
| SYNTHES1 | 6 | 6 | 0 | 5 | 19 | - | 0.121 | - | - | 1 | 0.007 | mesmo status, df rel 5.7e-09 |
| HS98 | 6 | 4 | 0 | 4 | 14 | - | 0.119 | - | - | 0 | 0.007 | mesmo status, df rel 0.0e+00 |
| HS23 | 2 | 5 | 0 | 4 | 17 | - | 0.129 | - | - | 1 | 0.007 | mesmo status, df rel 6.3e-09 |
| HS97 | 6 | 4 | 0 | 4 | 14 | - | 0.132 | - | - | 0 | 0.007 | mesmo status, df rel 0.0e+00 |
| BT13 | 5 | 1 | 0 | 5 | 15 | - | 0.125 | - | - | 0 | 0.007 | mesmo status, df rel 0.0e+00 |
| HATFLDH | 4 | 13 | 0 | 5 | 19 | - | 0.128 | - | - | 1 | 0.007 | mesmo status, df rel 3.5e-11 |
| HS43 | 4 | 3 | 0 | 5 | 21 | - | 0.132 | - | - | 1 | 0.007 | mesmo status, df rel 5.6e-13 |
| HS112 | 10 | 3 | 0 | 5 | 26 | - | 0.131 | - | - | 1 | 0.007 | mesmo status, df rel 5.7e-10 |
| MIFFLIN2 | 3 | 2 | 0 | 5 | 22 | - | 0.126 | - | - | 1 | 0.007 | mesmo status, df rel 2.4e-09 |
| FERRISDC | 2000 | 210 | 2 | 20 | 26007 | - | 837.329 | - | - | 1 | 0.007 | status difere (SC 1/istop 2), df rel 1.2e-04 |
| AVGASA | 8 | 10 | 0 | 7 | 18 | - | 0.188 | - | - | 1 | 0.007 | mesmo status, df rel 2.6e-10 |
| HS108 | 9 | 13 | 0 | 4 | 12 | - | 0.115 | - | - | 1 | 0.007 | mesmo status, df rel 1.4e-13 |
| HS71 | 4 | 2 | 0 | 4 | 16 | - | 0.116 | - | - | 1 | 0.007 | mesmo status, df rel 1.4e-10 |
| BT1 | 2 | 1 | 0 | 4 | 26 | - | 0.119 | - | - | 1 | 0.007 | mesmo status, df rel 4.8e-08 |
| HS69 | 4 | 2 | 0 | 5 | 26 | - | 0.121 | - | - | 1 | 0.008 | mesmo status, df rel 1.1e-12 |
| MAKELA2 | 3 | 3 | 0 | 7 | 20 | - | 0.120 | - | - | 1 | 0.008 | mesmo status, df rel 1.8e-10 |
| BIGGSC4 | 4 | 13 | 0 | 8 | 28 | - | 0.125 | - | - | 1 | 0.008 | mesmo status, df rel 5.4e-10 |
| HS49 | 5 | 2 | 0 | 5 | 36 | - | 0.129 | - | - | 1 | 0.008 | mesmo status, df rel 2.1e-12 |
| FLETCHER | 4 | 4 | 0 | 6 | 24 | - | 0.120 | - | - | 1 | 0.008 | mesmo status, df rel 3.4e-11 |
| HS78 | 5 | 3 | 0 | 6 | 14 | - | 0.118 | - | - | 1 | 0.008 | mesmo status, df rel 1.8e-09 |
| CHACONN1 | 3 | 3 | 0 | 7 | 18 | - | 0.117 | - | - | 1 | 0.008 | mesmo status, df rel 1.9e-09 |
| HS52 | 5 | 3 | 0 | 19 | 35 | - | 0.129 | - | - | 1 | 0.008 | mesmo status, df rel 1.9e-09 |
| HS53 | 5 | 3 | 0 | 15 | 27 | - | 0.121 | - | - | 1 | 0.008 | mesmo status, df rel 8.6e-11 |
| HS6 | 2 | 1 | 0 | 3 | 35 | - | 0.122 | - | - | 0 | 0.008 | mesmo status, df rel 2.4e-29 |
| BT8 | 5 | 2 | 0 | 4 | 28 | - | 0.121 | - | - | 1 | 0.008 | mesmo status, df rel 5.3e-10 |
| HS15 | 2 | 2 | 0 | 16 | 19 | - | 0.117 | - | - | 1 | 0.008 | mesmo status, df rel 7.8e-09 |
| TWOBARS | 2 | 2 | 0 | 11 | 23 | - | 0.118 | - | - | 1 | 0.008 | mesmo status, df rel 3.3e-09 |
| HS34 | 3 | 2 | 0 | 4 | 24 | - | 0.121 | - | - | 1 | 0.008 | mesmo status, df rel 1.1e-11 |
| ZECEVIC3 | 2 | 2 | 0 | 4 | 28 | - | 0.124 | - | - | 1 | 0.008 | mesmo status, df rel 3.4e-12 |
| HS22 | 2 | 2 | 0 | 10 | 22 | - | 0.120 | - | - | 1 | 0.008 | mesmo status, df rel 1.9e-09 |
| WACHBIEG | 3 | 2 | 0 | 9 | 25 | - | 0.121 | - | - | 1 | 0.009 | mesmo status, df rel 3.7e-09 |
| HS70 | 4 | 1 | 0 | 5 | 26 | - | 0.123 | - | - | 1 | 0.009 | mesmo status, df rel 8.3e-11 |
| HS105 | 8 | 1 | 0 | 5 | 28 | - | 0.128 | - | - | 1 | 0.009 | mesmo status, df rel 7.0e-02 |
| HS61 | 3 | 2 | 0 | 10 | 21 | - | 0.119 | - | - | 1 | 0.009 | mesmo status, df rel 8.6e-11 |
| POLAK6 | 5 | 4 | 0 | 6 | 26 | - | 0.123 | - | - | 1 | 0.009 | mesmo status, df rel 1.2e-12 |
| HS86 | 5 | 10 | 0 | 4 | 28 | - | 0.124 | - | - | 1 | 0.009 | mesmo status, df rel 1.0e-10 |
| HS111LNP | 10 | 3 | 0 | 5 | 31 | - | 0.135 | - | - | 1 | 0.009 | mesmo status, df rel 2.5e-10 |
| BT4 | 3 | 2 | 0 | 4 | 33 | - | 0.127 | - | - | 1 | 0.009 | mesmo status, df rel 8.6e-11 |
| HS100LNP | 7 | 2 | 0 | 4 | 29 | - | 0.124 | - | - | 1 | 0.010 | mesmo status, df rel 2.0e-11 |
| MADSEN | 3 | 6 | 0 | 7 | 24 | - | 0.123 | - | - | 1 | 0.010 | mesmo status, df rel 2.4e-10 |
| HS111 | 10 | 3 | 0 | 5 | 30 | - | 0.130 | - | - | 1 | 0.010 | mesmo status, df rel 1.0e-11 |
| BT3 | 5 | 3 | 0 | 24 | 43 | - | 0.131 | - | - | 1 | 0.010 | mesmo status, df rel 6.0e-09 |
| MISTAKE | 9 | 13 | 0 | 5 | 18 | - | 0.121 | - | - | 1 | 0.010 | mesmo status, df rel 2.0e-11 |
| HS107 | 9 | 6 | 0 | 10 | 39 | - | 0.133 | - | - | 1 | 0.010 | mesmo status, df rel 7.8e-09 |
| GIGOMEZ2 | 3 | 3 | 0 | 7 | 23 | - | 0.123 | - | - | 1 | 0.010 | mesmo status, df rel 1.0e-10 |
| TFI3 | 3 | 101 | 0 | 13 | 25 | - | 0.121 | - | - | 1 | 0.010 | mesmo status, df rel 1.8e-09 |
| PRIMALC2 | 231 | 7 | 2 | 7 | 40 | - | 0.149 | - | - | 1 | 0.010 | status difere (SC 1/istop 2), df rel 2.5e-09 |
| HS67 | 3 | 14 | 0 | 6 | 26 | - | 0.123 | - | - | 1 | 0.010 | mesmo status, df rel 2.3e-15 |
| CB2 | 3 | 3 | 0 | 7 | 23 | - | 0.119 | - | - | 1 | 0.010 | mesmo status, df rel 1.1e-09 |
| HS14 | 2 | 2 | 0 | 14 | 30 | - | 0.120 | - | - | 1 | 0.010 | mesmo status, df rel 5.9e-09 |
| HS79 | 5 | 3 | 0 | 22 | 42 | - | 0.129 | - | - | 1 | 0.011 | mesmo status, df rel 1.3e-10 |
| PRIMALC5 | 287 | 8 | 0 | 3 | 26 | - | 0.155 | - | - | 1 | 0.011 | mesmo status, df rel 1.7e-10 |
| TRY-B | 2 | 1 | 0 | 6 | 18 | - | 0.118 | - | - | 1 | 0.011 | mesmo status, df rel 2.7e-15 |
| GOULDQP1 | 32 | 17 | 0 | 5 | 57 | - | 0.160 | - | - | 1 | 0.011 | mesmo status, df rel 1.3e-16 |
| HS81 | 5 | 3 | 0 | 10 | 30 | - | 0.126 | - | - | 1 | 0.011 | mesmo status, df rel 7.6e-11 |
| GIGOMEZ3 | 3 | 3 | 0 | 15 | 32 | - | 0.126 | - | - | 1 | 0.011 | mesmo status, df rel 1.7e-10 |
| POLAK4 | 3 | 3 | 2 | 9 | 44 | - | 0.128 | - | - | 1 | 0.011 | status difere (SC 1/istop 2), df rel 5.2e-11 |
| HS19 | 2 | 2 | 0 | 10 | 38 | - | 0.130 | - | - | 1 | 0.011 | mesmo status, df rel 1.4e-10 |
| HS7 | 2 | 1 | 0 | 13 | 32 | - | 0.123 | - | - | 1 | 0.011 | mesmo status, df rel 5.0e-11 |
| HS54 | 6 | 1 | 0 | 13 | 24 | - | 0.123 | - | - | 1 | 0.011 | mesmo status, df rel 4.6e-03 |
| BT7 | 5 | 3 | 0 | 11 | 33 | - | 0.129 | - | - | 1 | 0.012 | mesmo status, df rel 1.0e-08 |
| DUAL4 | 75 | 1 | 0 | 5 | 15 | - | 0.125 | - | - | 1 | 0.012 | mesmo status, df rel 5.0e-09 |
| S277-280 | 4 | 4 | 0 | 7 | 14 | - | 0.117 | - | - | 1 | 0.012 | mesmo status, df rel 2.4e-09 |
| MINMAXRB | 3 | 4 | 0 | 4 | 38 | - | 0.128 | - | - | 1 | 0.012 | mesmo status, df rel 5.4e-10 |
| PRIMALC1 | 230 | 9 | 2 | 6 | 50 | - | 0.161 | - | - | 1 | 0.013 | status difere (SC 1/istop 2), df rel 2.1e-11 |
| GOFFIN | 51 | 50 | 0 | 2 | 4 | - | 0.123 | - | - | 1 | 0.013 | mesmo status, df rel 2.5e-11 |
| HS46 | 5 | 2 | 0 | 3 | 45 | - | 0.132 | - | - | 1 | 0.013 | mesmo status, df rel 2.8e-12 |
| HS119 | 16 | 8 | 0 | 7 | 59 | - | 0.146 | - | - | 1 | 0.013 | mesmo status, df rel 1.7e-10 |
| LINSPANH | 81 | 33 | 0 | 5 | 22 | - | 0.129 | - | - | 2 | 0.013 | status difere (SC 2/istop 0), df rel 0.0e+00 |
| ROSENMMX | 5 | 4 | 0 | 4 | 55 | - | 0.139 | - | - | 1 | 0.014 | mesmo status, df rel 7.1e-15 |
| BT6 | 5 | 2 | 0 | 18 | 42 | - | 0.133 | - | - | 1 | 0.014 | mesmo status, df rel 4.8e-10 |
| DALLASS | 46 | 31 | 2 | 5 | 475 | - | 1.064 | - | - | 1 | 0.014 | status difere (SC 1/istop 2), df rel 2.0e-15 |
| CSFI1 | 5 | 5 | 0 | 7 | 33 | - | 0.129 | - | - | 1 | 0.014 | mesmo status, df rel 2.8e-08 |
| HS39 | 4 | 2 | 0 | 15 | 43 | - | 0.130 | - | - | 1 | 0.014 | mesmo status, df rel 3.8e-09 |
| SMBANK | 117 | 64 | 2 | 5 | 468 | - | 2.282 | - | - | 1 | 0.015 | status difere (SC 1/istop 2), df rel 1.3e-16 |
| POLAK3 | 12 | 10 | 0 | 17 | 56 | - | 0.149 | - | - | 1 | 0.015 | mesmo status, df rel 2.5e-10 |
| CB3 | 3 | 3 | 0 | 24 | 44 | - | 0.130 | - | - | 1 | 0.015 | mesmo status, df rel 1.7e-09 |
| BT9 | 4 | 2 | 0 | 15 | 43 | - | 0.127 | - | - | 1 | 0.015 | mesmo status, df rel 3.8e-09 |
| CHACONN2 | 3 | 3 | 0 | 25 | 45 | - | 0.132 | - | - | 1 | 0.015 | mesmo status, df rel 1.5e-09 |
| ROBOT | 7 | 2 | 0 | 17 | 41 | - | 0.124 | - | - | 1 | 0.015 | mesmo status, df rel 2.1e-01 |
| BT10 | 2 | 2 | 0 | 22 | 52 | - | 0.129 | - | - | 1 | 0.015 | mesmo status, df rel 1.6e-08 |
| DUAL2 | 96 | 1 | 0 | 5 | 11 | - | 0.122 | - | - | 1 | 0.015 | mesmo status, df rel 7.6e-12 |
| CONGIGMZ | 3 | 5 | 0 | 13 | 38 | - | 0.125 | - | - | 1 | 0.015 | mesmo status, df rel 6.6e-10 |
| BYRDSPHR | 3 | 2 | 0 | 24 | 49 | - | 0.130 | - | - | 1 | 0.015 | mesmo status, df rel 5.4e-10 |
| HS11 | 2 | 1 | 0 | 27 | 50 | - | 0.128 | - | - | 1 | 0.015 | mesmo status, df rel 1.5e-10 |
| HS77 | 5 | 2 | 0 | 19 | 48 | - | 0.133 | - | - | 1 | 0.015 | mesmo status, df rel 1.2e-11 |
| SPIRAL | 3 | 2 | 0 | 4 | 85 | - | 0.147 | - | - | 1 | 0.016 | mesmo status, df rel 1.1e-10 |
| HIMMELBI | 100 | 12 | 0 | 19 | 58 | - | 0.160 | - | - | 1 | 0.016 | mesmo status, df rel 1.0e-12 |
| EIGMAXC | 202 | 202 | 0 | 6 | 13 | - | 0.175 | - | - | 1 | 0.016 | mesmo status, df rel 0.0e+00 |
| HS65 | 3 | 1 | 0 | 4 | 67 | - | 0.139 | - | - | 1 | 0.016 | mesmo status, df rel 8.0e-10 |
| EIGMINC | 202 | 202 | 0 | 5 | 22 | - | 0.200 | - | - | 1 | 0.017 | mesmo status, df rel 0.0e+00 |
| BT2 | 3 | 1 | 0 | 13 | 41 | - | 0.131 | - | - | 1 | 0.017 | mesmo status, df rel 2.3e-11 |
| BT11 | 5 | 3 | 0 | 21 | 52 | - | 0.135 | - | - | 1 | 0.017 | mesmo status, df rel 2.2e-08 |
| HS84 | 5 | 6 | 2 | 4 | 42 | - | 0.123 | - | - | 2 | 0.017 | mesmo status, df rel 7.2e-03 |
| DUAL1 | 85 | 1 | 0 | 3 | 19 | - | 0.136 | - | - | 1 | 0.017 | mesmo status, df rel 2.2e-10 |
| EXPFITA | 5 | 22 | 0 | 6 | 88 | - | 0.157 | - | - | 1 | 0.017 | mesmo status, df rel 7.4e-11 |
| HS73 | 4 | 3 | 0 | 5 | 57 | - | 0.133 | - | - | 1 | 0.017 | mesmo status, df rel 5.9e-10 |
| HS64 | 3 | 1 | 0 | 16 | 48 | - | 0.130 | - | - | 1 | 0.018 | mesmo status, df rel 2.5e-09 |
| LOTSCHD | 12 | 7 | 0 | 20 | 52 | - | 0.141 | - | - | 1 | 0.018 | mesmo status, df rel 3.3e-11 |
| POLAK5 | 3 | 2 | 0 | 6 | 27 | - | 0.125 | - | - | 0 | 0.018 | mesmo status, df rel 7.6e-12 |
| ERRINBAR | 18 | 9 | 0 | 14 | 171 | - | 0.226 | - | - | 1 | 0.018 | mesmo status, df rel 3.6e-10 |
| HS10 | 2 | 1 | 0 | 19 | 53 | - | 0.131 | - | - | 1 | 0.019 | mesmo status, df rel 6.1e-10 |
| HS68 | 4 | 2 | 0 | 11 | 75 | - | 0.144 | - | - | 1 | 0.019 | mesmo status, df rel 2.5e-08 |
| HALDMADS | 6 | 42 | 0 | 11 | 48 | - | 0.136 | - | - | 1 | 0.019 | mesmo status, df rel 2.6e-10 |
| SYNTHES3 | 17 | 23 | 0 | 5 | 64 | - | 0.151 | - | - | 1 | 0.020 | mesmo status, df rel 3.5e-11 |
| WOMFLET | 3 | 3 | 0 | 3 | 259 | - | 0.238 | - | - | 1 | 0.020 | mesmo status, df rel 2.9e-09 |
| CANTILVR | 5 | 1 | 0 | 22 | 60 | - | 0.136 | - | - | 1 | 0.020 | mesmo status, df rel 2.0e-09 |
| HS74 | 4 | 5 | 0 | 24 | 69 | - | 0.144 | - | - | 1 | 0.020 | mesmo status, df rel 7.4e-11 |
| DUAL3 | 111 | 1 | 0 | 5 | 15 | - | 0.131 | - | - | 1 | 0.021 | mesmo status, df rel 2.7e-10 |
| TFI2 | 3 | 101 | 0 | 10 | 21 | - | 0.122 | - | - | 1 | 0.021 | mesmo status, df rel 1.3e-09 |
| AVION2 | 49 | 15 | 2 | 5 | 71 | - | 0.179 | - | - | 2 | 0.021 | mesmo status, df rel 1.4e-09 |
| LHAIFAM | 99 | 150 | 4 | 21 | 2 | - | 0.113 | - | - | 4 | 0.021 | mesmo status, df rel 0.0e+00 |
| STANCMIN | 3 | 2 | 0 | 18 | 73 | - | 0.136 | - | - | 1 | 0.022 | mesmo status, df rel 4.4e-09 |
| HS47 | 5 | 3 | 0 | 4 | 68 | - | 0.144 | - | - | 1 | 0.022 | mesmo status, df rel 2.7e-02 |
| CRESC4 | 6 | 8 | 0 | 12 | 55 | - | 0.136 | - | - | 1 | 0.022 | mesmo status, df rel 9.9e-09 |
| DUALC2 | 7 | 229 | 0 | 8 | 23 | - | 0.119 | - | - | 1 | 0.022 | mesmo status, df rel 7.0e-09 |
| SYNTHES2 | 11 | 15 | 0 | 5 | 110 | - | 0.162 | - | - | 1 | 0.023 | mesmo status, df rel 5.5e-08 |
| HS118 | 15 | 29 | 0 | 6 | 121 | - | 0.175 | - | - | 1 | 0.023 | mesmo status, df rel 3.4e-16 |
| RK23 | 17 | 11 | 0 | 9 | 56 | - | 0.149 | - | - | 1 | 0.023 | mesmo status, df rel 3.1e-09 |
| HIMMELBK | 24 | 14 | 0 | 5 | 70 | - | 0.158 | - | - | 1 | 0.023 | mesmo status, df rel 5.7e-12 |
| DUALC5 | 8 | 278 | 0 | 9 | 17 | - | 0.119 | - | - | 1 | 0.024 | mesmo status, df rel 5.5e-09 |
| DEMBO7 | 16 | 21 | 0 | 12 | 171 | - | 0.226 | - | - | 1 | 0.024 | mesmo status, df rel 1.7e-11 |
| TFI1 | 3 | 101 | 0 | 9 | 32 | - | 0.124 | - | - | 1 | 0.024 | mesmo status, df rel 1.9e-10 |
| ACOPP14 | 38 | 68 | 2 | 7 | 726 | - | 1.435 | - | - | 1 | 0.025 | status difere (SC 1/istop 2), df rel 1.2e-09 |
| DIXCHLNG | 10 | 5 | 2 | 7 | 126 | - | 0.184 | - | - | 1 | 0.025 | status difere (SC 1/istop 2), df rel 2.2e-15 |
| PRIMALC8 | 520 | 8 | 2 | 5 | 54 | - | 0.377 | - | - | 1 | 0.025 | status difere (SC 1/istop 2), df rel 2.2e-10 |
| DNIEPER | 57 | 24 | 0 | 13 | 111 | - | 0.191 | - | - | 1 | 0.026 | mesmo status, df rel 4.3e-10 |
| GROUPING | 100 | 125 | 0 | 7 | 59 | - | 0.144 | - | - | 1 | 0.026 | mesmo status, df rel 3.8e-09 |
| HS100 | 7 | 4 | 2 | 6 | 164 | - | 0.192 | - | - | 1 | 0.028 | status difere (SC 1/istop 2), df rel 2.1e-11 |
| HS103 | 7 | 6 | 0 | 13 | 130 | - | 0.183 | - | - | 1 | 0.028 | mesmo status, df rel 7.3e-09 |
| DIPIGRI | 7 | 4 | 2 | 7 | 169 | - | 0.195 | - | - | 1 | 0.028 | status difere (SC 1/istop 2), df rel 1.8e-12 |
| HS26 | 3 | 1 | 0 | 3 | 156 | - | 0.185 | - | - | 1 | 0.029 | mesmo status, df rel 1.4e-12 |
| HS109 | 9 | 10 | 0 | 29 | 171 | - | 0.207 | - | - | 1 | 0.029 | mesmo status, df rel 8.7e-10 |
| DUALC1 | 9 | 215 | 0 | 11 | 17 | - | 0.116 | - | - | 1 | 0.029 | mesmo status, df rel 2.4e-09 |
| MRIBASIS | 24 | 55 | 0 | 8 | 87 | - | 0.188 | - | - | 0 | 0.029 | mesmo status, df rel 0.0e+00 |
| HS90 | 4 | 1 | 0 | 11 | 40 | - | 0.135 | - | - | 1 | 0.030 | mesmo status, df rel 1.5e-06 |
| HS100MOD | 7 | 4 | 2 | 6 | 183 | - | 0.217 | - | - | 1 | 0.030 | status difere (SC 1/istop 2), df rel 2.2e-11 |
| OPTCNTRL | 29 | 20 | 0 | 12 | 66 | - | 0.165 | - | - | 1 | 0.032 | mesmo status, df rel 4.2e-09 |
| PT | 2 | 501 | 0 | 14 | 35 | - | 0.123 | - | - | 1 | 0.032 | mesmo status, df rel 2.8e-17 |
| BURKEHAN | 1 | 1 | 6 | 21 | 13 | - | 0.113 | - | - | 6 | 0.032 | mesmo status, df rel 0.0e+00 |
| HS102 | 7 | 6 | 0 | 22 | 158 | - | 0.198 | - | - | 1 | 0.032 | mesmo status, df rel 2.0e-08 |
| PRODPL1 | 60 | 29 | 0 | 10 | 68 | - | 0.179 | - | - | 1 | 0.034 | mesmo status, df rel 3.2e-09 |
| SSEBNLN | 192 | 96 | 0 | 5 | 86 | - | 0.207 | - | - | 0 | 0.034 | mesmo status, df rel 3.0e-14 |
| HS72 | 4 | 2 | 0 | 18 | 88 | - | 0.148 | - | - | 1 | 0.034 | mesmo status, df rel 3.9e-07 |
| WATER | 31 | 10 | 0 | 26 | 115 | - | 0.180 | - | - | 1 | 0.034 | mesmo status, df rel 7.0e-11 |
| HS88 | 2 | 1 | 0 | 19 | 61 | - | 0.138 | - | - | 1 | 0.034 | mesmo status, df rel 7.2e-06 |
| EXPFITB | 5 | 102 | 0 | 5 | 177 | - | 0.206 | - | - | 1 | 0.035 | mesmo status, df rel 1.5e-10 |
| HS101 | 7 | 6 | 0 | 27 | 186 | - | 0.210 | - | - | 1 | 0.035 | mesmo status, df rel 4.1e-08 |
| EIGMINA | 101 | 101 | 6 | 25 | 94 | - | 0.229 | - | - | 4 | 0.035 | mesmo status, df rel 0.0e+00 |
| PRODPL0 | 60 | 29 | 0 | 14 | 79 | - | 0.169 | - | - | 1 | 0.036 | mesmo status, df rel 1.6e-09 |
| DEGENLPA | 20 | 15 | 2 | 17 | 256 | - | 0.273 | - | - | 1 | 0.036 | status difere (SC 1/istop 2), df rel 8.0e-10 |
| FEEDLOC | 87 | 307 | 0 | 6 | 53 | - | 0.152 | - | - | 1 | 0.037 | mesmo status, df rel 0.0e+00 |
| LOOTSMA | 3 | 2 | 6 | 20 | 60 | - | 0.129 | - | - | 6 | 0.037 | mesmo status, df rel 0.0e+00 |
| ZAMB2-8 | 132 | 48 | 0 | 6 | 62 | - | 0.235 | - | - | 1 | 0.038 | mesmo status, df rel 3.2e-11 |
| TENBARS3 | 18 | 8 | 0 | 9 | 238 | - | 0.261 | - | - | 1 | 0.038 | mesmo status, df rel 4.8e-10 |
| EIGMAXB | 101 | 101 | 0 | 6 | 78 | - | 0.217 | - | - | 1 | 0.038 | mesmo status, df rel 2.7e-11 |
| SIPOW4 | 4 | 2000 | 0 | 9 | 26 | - | 0.129 | - | - | 1 | 0.039 | mesmo status, df rel 4.5e-10 |
| TENBARS4 | 18 | 9 | 0 | 17 | 240 | - | 0.289 | - | - | 1 | 0.039 | mesmo status, df rel 5.4e+00 |
| SIPOW2M | 2 | 2000 | 0 | 8 | 29 | - | 0.132 | - | - | 1 | 0.040 | mesmo status, df rel 2.0e-10 |
| DUALC8 | 8 | 503 | 0 | 17 | 29 | - | 0.128 | - | - | 1 | 0.041 | mesmo status, df rel 7.1e-09 |
| HS114 | 10 | 11 | 2 | 7 | 272 | - | 0.309 | - | - | 1 | 0.042 | status difere (SC 1/istop 2), df rel 4.1e-10 |
| HS75 | 4 | 5 | 2 | 39 | 299 | - | 0.241 | - | - | 1 | 0.042 | status difere (SC 1/istop 2), df rel 1.2e-10 |
| KOWOSBNE | 4 | 11 | 6 | 22 | 104 | - | 0.151 | - | - | 6 | 0.042 | mesmo status, df rel 0.0e+00 |
| DALLASM | 196 | 151 | 2 | 5 | 367 | - | 3.024 | - | - | 1 | 0.043 | status difere (SC 1/istop 2), df rel 1.7e-14 |
| EIGMINB | 101 | 101 | 0 | 5 | 31 | - | 0.160 | - | - | 1 | 0.043 | mesmo status, df rel 9.6e-01 |
| HS113 | 10 | 8 | 2 | 6 | 238 | - | 0.250 | - | - | 1 | 0.044 | status difere (SC 1/istop 2), df rel 1.5e-11 |
| HET-Z | 2 | 1002 | 0 | 13 | 28 | - | 0.124 | - | - | 1 | 0.046 | mesmo status, df rel 0.0e+00 |
| HS104 | 8 | 6 | 0 | 9 | 57 | - | 0.146 | - | - | 6 | 0.046 | status difere (SC 6/istop 0), df rel 5.9e-02 |
| ELATTAR | 7 | 102 | 2 | 16 | 121 | - | 0.167 | - | - | 1 | 0.046 | status difere (SC 1/istop 2), df rel 9.9e-01 |
| HS13 | 2 | 1 | 0 | 23 | 105 | - | 0.144 | - | - | 0 | 0.046 | mesmo status, df rel 1.1e-16 |
| SPANHYD | 81 | 33 | 2 | 5 | 53 | - | 0.175 | - | - | 2 | 0.047 | mesmo status, df rel 1.9e-10 |
| ALJAZZAF | 1000 | 1 | 0 | 23 | 42 | - | 0.183 | - | - | 1 | 0.047 | mesmo status, df rel 1.4e-12 |
| S365MOD | 7 | 5 | 6 | 23 | 165 | - | 0.182 | - | - | 6 | 0.049 | mesmo status, df rel 0.0e+00 |
| HS99 | 7 | 2 | 2 | 18 | 148 | - | 0.180 | - | - | 2 | 0.049 | mesmo status, df rel 8.0e-14 |
| ZAMB2-9 | 132 | 48 | 0 | 7 | 79 | - | 0.279 | - | - | 1 | 0.049 | mesmo status, df rel 1.7e-12 |
| SWOPF | 83 | 92 | 0 | 14 | 744 | - | 2.942 | - | - | 1 | 0.049 | mesmo status, df rel 5.7e-09 |
| ALLINITC | 3 | 1 | 0 | 21 | 98 | - | 0.146 | - | - | 0 | 0.050 | mesmo status, df rel 3.5e-16 |
| TARGUS | 162 | 63 | 0 | 18 | 100 | - | 0.313 | - | - | 1 | 0.051 | mesmo status, df rel 9.0e-13 |
| HS89 | 3 | 1 | 0 | 11 | 66 | - | 0.144 | - | - | 1 | 0.055 | mesmo status, df rel 2.2e-06 |
| SIPOW1M | 2 | 2000 | 0 | 9 | 35 | - | 0.129 | - | - | 1 | 0.055 | mesmo status, df rel 3.0e-10 |
| DEGENLPB | 20 | 15 | 2 | 23 | 674 | - | 0.591 | - | - | 1 | 0.057 | status difere (SC 1/istop 2), df rel 3.2e-08 |
| ZAMB2-11 | 264 | 96 | 0 | 7 | 98 | - | 0.413 | - | - | 1 | 0.057 | mesmo status, df rel 8.5e-10 |
| ANTWERP | 27 | 10 | 2 | 12 | 55010 | - | 57.530 | - | - | 2 | 0.057 | mesmo status, df rel 1.7e-02 |
| ALLINITA | 3 | 4 | 2 | 24 | 138 | - | 0.164 | - | - | 1 | 0.057 | status difere (SC 1/istop 2), df rel 2.1e-10 |
| LEAKNET | 156 | 153 | 2 | 16 | 32501 | - | 223.882 | - | - | 1 | 0.062 | status difere (SC 1/istop 2), df rel 1.4e-09 |
| SSEBLIN | 192 | 72 | 0 | 5 | 79 | - | 0.206 | - | - | 0 | 0.063 | mesmo status, df rel 8.3e-15 |
| LEWISPOL | 6 | 9 | 6 | 29 | 50137 | - | 16.850 | - | - | 6 | 0.063 | mesmo status, df rel 3.4e-04 |
| OET1 | 3 | 1002 | 0 | 14 | 33 | - | 0.135 | - | - | 1 | 0.065 | mesmo status, df rel 9.8e-11 |
| STATIC3 | 434 | 96 | 2 | 3 | 1 | - | 0.114 | - | - | 4 | 0.067 | mesmo status, df rel 1.4e+12 |
| TENBARS1 | 18 | 9 | 0 | 21 | 442 | - | 0.408 | - | - | 1 | 0.070 | mesmo status, df rel 3.8e-10 |
| DISC2 | 29 | 23 | 6 | 25 | 167 | - | 0.207 | - | - | 6 | 0.072 | mesmo status, df rel 0.0e+00 |
| NASH | 18 | 24 | 6 | 25 | 114 | - | 0.177 | - | - | 6 | 0.076 | mesmo status, df rel 0.0e+00 |
| TRUSPYR2 | 11 | 11 | 2 | 17 | 506 | - | 0.356 | - | - | 1 | 0.076 | status difere (SC 1/istop 2), df rel 3.1e-09 |
| NET1 | 43 | 57 | 0 | 28 | 235 | - | 0.360 | - | - | 1 | 0.077 | mesmo status, df rel 1.3e-09 |
| TRUSPYR1 | 11 | 4 | 0 | 19 | 668 | - | 0.434 | - | - | 1 | 0.077 | mesmo status, df rel 1.1e-08 |
| DISCS | 33 | 66 | 6 | 27 | 5167 | - | 3.091 | - | - | 0 | 0.078 | status difere (SC 0/istop 6), df rel 5.1e-01 |
| TENBARS2 | 18 | 8 | 0 | 21 | 476 | - | 0.419 | - | - | 1 | 0.078 | mesmo status, df rel 3.8e-10 |
| QPCBLEND | 83 | 74 | 2 | 11 | 692 | - | 1.611 | - | - | 1 | 0.079 | status difere (SC 1/istop 2), df rel 8.0e-08 |
| LAUNCH | 25 | 29 | 2 | 6 | 583 | - | 0.622 | - | - | 1 | 0.084 | status difere (SC 1/istop 2), df rel 7.3e-10 |
| OET3 | 4 | 1002 | 0 | 15 | 40 | - | 0.138 | - | - | 1 | 0.087 | mesmo status, df rel 1.9e-11 |
| ACOPP30 | 72 | 142 | 2 | 14 | 4642 | - | 16.459 | - | - | 1 | 0.088 | status difere (SC 1/istop 2), df rel 1.3e-06 |
| HS92 | 6 | 1 | 0 | 19 | 76 | - | 0.163 | - | - | 1 | 0.091 | mesmo status, df rel 4.3e-06 |
| PRIMAL1 | 325 | 85 | 0 | 4 | 69 | - | 0.388 | - | - | 1 | 0.092 | mesmo status, df rel 5.8e-13 |
| HIMMELBJ | 43 | 14 | 2 | 23 | 20324 | - | 14.447 | - | - | 1 | 0.093 | status difere (SC 1/istop 2), df rel 6.7e-12 |
| QPNBLEND | 83 | 74 | 2 | 15 | 828 | - | 1.770 | - | - | 1 | 0.093 | status difere (SC 1/istop 2), df rel 3.3e-08 |
| OPTPRLOC | 30 | 30 | 2 | 7 | 555 | - | 0.406 | - | - | 1 | 0.094 | status difere (SC 1/istop 2), df rel 5.4e-12 |
| HS99EXP | 28 | 21 | 6 | 36 | 140306 | - | 144.511 | - | - | 6 | 0.102 | mesmo status, df rel 1.5e+03 |
| GOULDQP2 | 19999 | 9999 | 0 | 5 | 3 | - | 0.139 | - | - | 1 | 0.102 | mesmo status, df rel 2.6e-13 |
| MODEL | 42 | 38 | 6 | 24 | 363 | - | 0.381 | - | - | 6 | 0.105 | mesmo status, df rel 0.0e+00 |
| OET2 | 3 | 1002 | 0 | 15 | 49 | - | 0.143 | - | - | 1 | 0.105 | mesmo status, df rel 2.0e-09 |
| DEGENQP | 10 | 245 | 0 | 1 | 2 | - | 0.113 | - | - | 0 | 0.106 | mesmo status, df rel 0.0e+00 |
| ZAMB2-10 | 264 | 96 | 0 | 8 | 234 | - | 0.744 | - | - | 1 | 0.106 | mesmo status, df rel 1.5e-11 |
| HS85 | 5 | 38 | 2 | 5 | 72 | - | 0.159 | - | - | 1 | 0.109 | status difere (SC 1/istop 2), df rel 6.1e-12 |
| OET4 | 4 | 1002 | 0 | 15 | 46 | - | 0.144 | - | - | 1 | 0.113 | mesmo status, df rel 1.0e-09 |
| SIPOW2 | 2 | 2000 | 0 | 10 | 30 | - | 0.132 | - | - | 0 | 0.116 | mesmo status, df rel 5.7e-14 |
| NET2 | 133 | 160 | 0 | 21 | 203 | - | 0.555 | - | - | 1 | 0.116 | mesmo status, df rel 1.2e-09 |
| SIPOW3 | 4 | 2000 | 0 | 8 | 22 | - | 0.129 | - | - | 1 | 0.120 | mesmo status, df rel 0.0e+00 |
| MANNE | 5999 | 4000 | 0 | 3 | 47 | - | 0.205 | - | - | 0 | 0.128 | mesmo status, df rel 1.1e-10 |
| KSIP | 20 | 1001 | 0 | 9 | 54 | - | 0.170 | - | - | 1 | 0.129 | mesmo status, df rel 1.3e-09 |
| HS91 | 5 | 1 | 0 | 18 | 60 | - | 0.153 | - | - | 1 | 0.129 | mesmo status, df rel 4.0e-06 |
| AIRPORT | 84 | 42 | 0 | 20 | 83 | - | 0.222 | - | - | 1 | 0.130 | mesmo status, df rel 2.3e-10 |
| ACOPP57 | 128 | 274 | 2 | 18 | 2449 | - | 14.779 | - | - | 1 | 0.143 | status difere (SC 1/istop 2), df rel 1.3e-08 |
| GMNCASE1 | 175 | 300 | 0 | 12 | 62 | - | 0.377 | - | - | 1 | 0.146 | mesmo status, df rel 5.1e-07 |
| CORE1 | 65 | 59 | 2 | 18 | 8943 | - | 23.723 | - | - | 0 | 0.148 | status difere (SC 0/istop 2), df rel 6.5e-10 |
| MESH | 33 | 48 | 6 | 26 | 3607 | - | 1.907 | - | - | 6 | 0.155 | mesmo status, df rel 1.1e-10 |
| SIPOW1 | 2 | 2000 | 0 | 10 | 37 | - | 0.133 | - | - | 0 | 0.156 | mesmo status, df rel 2.7e-15 |
| EXPFITC | 5 | 502 | 2 | 7 | 348 | - | 0.326 | - | - | 1 | 0.160 | status difere (SC 1/istop 2), df rel 4.5e-10 |
| QPNBOEI2 | 143 | 185 | 2 | 26 | 1957 | - | 5.617 | - | - | 1 | 0.160 | status difere (SC 1/istop 2), df rel 2.3e-03 |
| TRIMLOSS | 142 | 75 | 0 | 4 | 3436 | - | 4.035 | - | - | 2 | 0.168 | status difere (SC 2/istop 0), df rel 4.2e-13 |
| OET6 | 5 | 1002 | 0 | 15 | 49 | - | 0.145 | - | - | 1 | 0.172 | mesmo status, df rel 8.5e-02 |
| MOSARQP2 | 2500 | 700 | 0 | 5 | 315 | - | 0.745 | - | - | 0 | 0.178 | mesmo status, df rel 4.7e-11 |
| STEENBRD | 468 | 108 | 0 | 17 | 1698 | - | 1.994 | - | - | 1 | 0.180 | mesmo status, df rel 4.9e-02 |
| HS117 | 15 | 5 | 2 | 6 | 675 | - | 0.484 | - | - | 1 | 0.181 | status difere (SC 1/istop 2), df rel 8.3e-15 |
| HS116 | 13 | 15 | 2 | 16 | 2989 | - | 1.945 | - | - | 1 | 0.184 | status difere (SC 1/istop 2), df rel 9.9e-08 |
| GMNCASE3 | 175 | 1050 | 0 | 16 | 63 | - | 0.400 | - | - | 1 | 0.189 | mesmo status, df rel 2.7e-07 |
| GMNCASE2 | 175 | 1050 | 0 | 12 | 49 | - | 0.398 | - | - | 1 | 0.191 | mesmo status, df rel 6.7e-07 |
| MINMAXBD | 5 | 20 | 2 | 7 | 849 | - | 0.546 | - | - | 1 | 0.197 | status difere (SC 1/istop 2), df rel 1.4e-09 |
| BATCH | 48 | 73 | 2 | 18 | 806 | - | 0.584 | - | - | 2 | 0.207 | mesmo status, df rel 3.9e-10 |
| STEENBRA | 432 | 108 | 0 | 30 | 94 | - | 0.234 | - | - | 1 | 0.228 | mesmo status, df rel 5.9e-13 |
| STEENBRF | 468 | 108 | 0 | 15 | 798 | - | 2.008 | - | - | 1 | 0.228 | mesmo status, df rel 1.3e-02 |
| HAGER3 | 5000 | 2500 | 0 | 17 | 29 | - | 2.929 | - | - | 1 | 0.252 | mesmo status, df rel 2.8e-13 |
| SINROSNB | 1000 | 1998 | 0 | 4 | 2588 | - | 3.579 | - | - | 0 | 0.259 | mesmo status, df rel 1.6e-09 |
| READING6 | 101 | 50 | 0 | 21 | 647 | - | 1.438 | - | - | 1 | 0.267 | mesmo status, df rel 4.3e-12 |
| QPCBOEI2 | 143 | 185 | 2 | 30 | 2310 | - | 6.878 | - | - | 1 | 0.274 | status difere (SC 1/istop 2), df rel 1.9e-10 |
| LISWET5 | 2002 | 2000 | 2 | 5 | 1285 | - | 70.798 | - | - | 1 | 0.279 | status difere (SC 1/istop 2), df rel 8.0e-06 |
| STEENBRB | 468 | 108 | 0 | 15 | 668 | - | 1.705 | - | - | 1 | 0.281 | mesmo status, df rel 3.4e-02 |
| DALLASL | 906 | 667 | 2 | 5 | 613 | - | 14.872 | - | - | 1 | 0.281 | status difere (SC 1/istop 2), df rel 1.1e-14 |
| TABLE8 | 1271 | 72 | 0 | 6 | 12 | - | 0.163 | - | - | 1 | 0.290 | mesmo status, df rel 7.2e-12 |
| SOSQP1 | 5000 | 2501 | 0 | 5 | 6 | - | 1.013 | - | - | 0 | 0.304 | mesmo status, df rel 9.3e-06 |
| HYDROELS | 167 | 336 | 2 | 6 | 6930 | - | 8.342 | - | - | 1 | 0.312 | status difere (SC 1/istop 2), df rel 4.5e-10 |
| CONCON | 15 | 11 | 2 | 24 | 2314 | - | 1.342 | - | - | 1 | 0.313 | status difere (SC 1/istop 2), df rel 5.0e-13 |
| MCONCON | 15 | 11 | 2 | 25 | 2385 | - | 1.323 | - | - | 1 | 0.323 | status difere (SC 1/istop 2), df rel 3.9e-13 |
| DTOC1L | 5994 | 3996 | 0 | 3 | 12 | - | 0.175 | - | - | 1 | 0.329 | mesmo status, df rel 4.3e-11 |
| KISSING | 127 | 903 | 6 | 22 | 138 | - | 0.261 | - | - | 6 | 0.333 | mesmo status, df rel 2.5e-01 |
| LUKVLI3 | 10000 | 2 | 2 | 5 | 68 | - | 0.347 | - | - | 1 | 0.339 | status difere (SC 1/istop 2), df rel 1.2e-13 |
| CSFI2 | 5 | 5 | 0 | 15 | 250 | - | 0.224 | - | - | 0 | 0.344 | mesmo status, df rel 2.6e-08 |
| STEERING | 1999 | 1600 | 0 | 10 | 67 | - | 2.943 | - | - | 1 | 0.348 | mesmo status, df rel 7.7e-08 |
| QPCBOEI1 | 384 | 440 | 2 | 20 | 543 | - | 1.079 | - | - | 1 | 0.348 | status difere (SC 1/istop 2), df rel 1.3e-10 |
| KISSING2 | 94 | 625 | 0 | 12 | 490 | - | 1.229 | - | - | 1 | 0.354 | mesmo status, df rel 2.4e-01 |
| MSS1 | 90 | 73 | 0 | 10 | 57 | - | 0.142 | - | - | 1 | 0.354 | mesmo status, df rel 4.4e-01 |
| HAGER1 | 5000 | 2500 | 0 | 25 | 50 | - | 4.908 | - | - | 1 | 0.359 | mesmo status, df rel 2.3e-09 |
| LAKES | 90 | 78 | 6 | 17 | 79554 | - | 177.411 | - | - | 2 | 0.366 | mesmo status, df rel 7.1e+05 |
| DECONVC | 51 | 1 | 0 | 5 | 23 | - | 0.128 | - | - | 1 | 0.383 | mesmo status, df rel 2.4e-13 |
| DTOC1NA | 5994 | 3996 | 0 | 3 | 14 | - | 0.199 | - | - | 1 | 0.391 | mesmo status, df rel 1.4e-10 |
| QPCSTAIR | 385 | 356 | 2 | 14 | 356 | - | 2.492 | - | - | 1 | 0.401 | status difere (SC 1/istop 2), df rel 8.3e-11 |
| LUKVLE3 | 10000 | 2 | 0 | 4 | 27 | - | 0.194 | - | - | 1 | 0.401 | mesmo status, df rel 1.8e-10 |
| TRO5X5 | 108 | 41 | 6 | 22 | 5135 | - | 7.452 | - | - | 6 | 0.421 | mesmo status, df rel 5.7e-01 |
| DTOC3 | 4497 | 2998 | 0 | 17 | 45 | - | 3.115 | - | - | 1 | 0.431 | mesmo status, df rel 1.2e-07 |
| LISWET3 | 2002 | 2000 | 2 | 11 | 1211 | - | 58.705 | - | - | 1 | 0.432 | status difere (SC 1/istop 2), df rel 1.7e-07 |
| STEENBRE | 540 | 126 | 2 | 20 | 2577 | - | 7.569 | - | - | 0 | 0.441 | status difere (SC 0/istop 2), df rel 2.4e-02 |
| ACOPR30 | 72 | 202 | 2 | 13 | 4454 | - | 15.927 | - | - | 1 | 0.445 | status difere (SC 1/istop 2), df rel 1.3e-06 |
| DTOC4 | 4497 | 2998 | 0 | 13 | 42 | - | 3.550 | - | - | 1 | 0.448 | mesmo status, df rel 1.3e-06 |
| DEGENQPC | 50 | 39225 | 0 | 1 | 2 | - | 0.122 | - | - | 0 | 0.457 | mesmo status, df rel 0.0e+00 |
| DTOC1NB | 5994 | 3996 | 0 | 3 | 15 | - | 0.210 | - | - | 1 | 0.467 | mesmo status, df rel 5.9e-10 |
| MOSARQP1 | 2500 | 700 | 2 | 12 | 5069 | - | 12.369 | - | - | 1 | 0.472 | status difere (SC 1/istop 2), df rel 8.3e-12 |
| LISWET6 | 2002 | 2000 | 2 | 10 | 1220 | - | 84.111 | - | - | 1 | 0.478 | status difere (SC 1/istop 2), df rel 1.0e-07 |
| TABLE7 | 624 | 230 | 0 | 24 | 206 | - | 3.104 | - | - | 1 | 0.510 | mesmo status, df rel 6.3e-14 |
| ACOPP118 | 344 | 608 | 2 | 7 | 6189 | - | 91.501 | - | - | 1 | 0.511 | status difere (SC 1/istop 2), df rel 1.2e-08 |
| LUKVLI13 | 9998 | 6664 | 0 | 5 | 28 | - | 0.254 | - | - | 1 | 0.537 | mesmo status, df rel 1.2e-11 |
| LISWET4 | 2002 | 2000 | 2 | 11 | 1901 | - | 107.171 | - | - | 1 | 0.541 | status difere (SC 1/istop 2), df rel 1.2e-06 |
| HIE1372D | 637 | 525 | 0 | 28 | 102 | - | 0.792 | - | - | 1 | 0.549 | mesmo status, df rel 1.5e-12 |
| LUKVLI12 | 9997 | 7497 | 0 | 5 | 31 | - | 1.066 | - | - | 1 | 0.554 | mesmo status, df rel 6.2e-10 |
| OET5 | 5 | 1002 | 0 | 16 | 453 | - | 0.471 | - | - | 1 | 0.554 | mesmo status, df rel 1.2e-10 |
| YORKNET | 312 | 256 | 6 | 25 | 50568 | - | 29.109 | - | - | 6 | 0.566 | mesmo status, df rel 1.9e+00 |
| OPTCTRL3 | 4499 | 3000 | 2 | 11 | 161 | - | 30.093 | - | - | 1 | 0.567 | status difere (SC 1/istop 2), df rel 7.6e-08 |
| OPTCTRL6 | 4499 | 3000 | 2 | 11 | 161 | - | 30.244 | - | - | 1 | 0.572 | status difere (SC 1/istop 2), df rel 7.6e-08 |
| QPNSTAIR | 385 | 356 | 2 | 13 | 486 | - | 3.553 | - | - | 1 | 0.586 | status difere (SC 1/istop 2), df rel 1.8e-10 |
| HELSBY | - | - | - | - | - | - | timeout | - | - | 1 | 0.592 | - |
| CORE2 | 157 | 134 | 0 | 11 | 1939 | - | 11.346 | - | - | 1 | 0.595 | mesmo status, df rel 9.9e-10 |
| LUKVLI9 | 10000 | 6 | 2 | 4 | 67 | - | 0.398 | - | - | 2 | 0.601 | mesmo status, df rel 8.2e-09 |
| DTOC1ND | 5994 | 3996 | 0 | 4 | 169 | - | 1.199 | - | - | 1 | 0.604 | mesmo status, df rel 8.4e-11 |
| NET3 | 427 | 521 | 2 | 20 | 853 | - | 9.399 | - | - | 1 | 0.608 | status difere (SC 1/istop 2), df rel 1.2e-09 |
| STEENBRG | 540 | 126 | 0 | 17 | 1178 | - | 3.782 | - | - | 1 | 0.614 | mesmo status, df rel 8.3e-02 |
| AGG | 163 | 488 | 2 | 29 | 85364 | - | 470.252 | - | - | 2 | 0.615 | mesmo status, df rel 2.1e-01 |
| PRIMAL2 | 649 | 96 | 0 | 4 | 67 | - | 0.490 | - | - | 1 | 0.617 | mesmo status, df rel 3.0e-13 |
| BIGBANK | 1922 | 1112 | 2 | 6 | 8664 | - | 122.046 | - | - | 1 | 0.618 | status difere (SC 1/istop 2), df rel 3.3e-15 |
| SPIN2OP | 102 | 100 | 0 | 12 | 3104 | - | 34.748 | - | - | 1 | 0.650 | mesmo status, df rel 1.3e-17 |
| LUKVLE9 | 10000 | 6 | 0 | 4 | 194 | - | 0.591 | - | - | 1 | 0.675 | mesmo status, df rel 2.8e-07 |
| BLOCKQP1 | 10010 | 5001 | 0 | 3 | 3 | - | 0.175 | - | - | 1 | 0.689 | mesmo status, df rel 7.3e-14 |
| OET7 | 7 | 1002 | 0 | 15 | 50 | - | 0.152 | - | - | 1 | 0.689 | mesmo status, df rel 8.7e-02 |
| LUKVLI14 | 9998 | 6664 | 0 | 5 | 37 | - | 0.229 | - | - | 1 | 0.705 | mesmo status, df rel 1.6e-12 |
| BLOCKQP2 | 10010 | 5001 | 0 | 4 | 13 | - | 4.813 | - | - | 0 | 0.714 | mesmo status, df rel 6.8e-13 |
| ORTHRGDS | 5003 | 2500 | 0 | 15 | 55 | - | 0.286 | - | - | 1 | 0.734 | mesmo status, df rel 1.9e-10 |
| PRIMAL3 | 745 | 111 | 0 | 5 | 136 | - | 2.350 | - | - | 1 | 0.736 | mesmo status, df rel 1.7e-10 |
| JANNSON3 | - | - | - | - | - | - | JtJ_nao_cabe | - | - | 1 | 0.742 | - |
| UBH1 | 8997 | 6000 | 0 | 20 | 184 | - | 71.250 | - | - | 1 | 0.775 | mesmo status, df rel 4.2e-08 |
| DTOC1NC | 5994 | 3996 | 0 | 5 | 28 | - | 0.275 | - | - | 1 | 0.787 | mesmo status, df rel 8.4e-11 |
| ACOPR14 | 38 | 96 | 2 | 7 | 437 | - | 0.984 | - | - | 2 | 0.791 | mesmo status, df rel 6.7e-09 |
| JANNSON4 | 10000 | 2 | 0 | 3 | 13 | - | 4.683 | - | - | 1 | 0.821 | mesmo status, df rel 3.7e-16 |
| GRIDNETB | 7564 | 3844 | 0 | 17 | 49 | - | 1.257 | - | - | 1 | 0.851 | mesmo status, df rel 2.6e-08 |
| QPNBAND | 50000 | 25000 | 0 | 1 | 3 | - | 0.150 | - | - | 0 | 0.863 | mesmo status, df rel 0.0e+00 |
| HAGER4 | 5000 | 2500 | 0 | 19 | 388 | - | 7.888 | - | - | 1 | 0.883 | mesmo status, df rel 4.7e-09 |
| ORTHREGD | 5003 | 2500 | 0 | 17 | 58 | - | 0.296 | - | - | 1 | 0.886 | mesmo status, df rel 2.0e-10 |
| HAIFAM | 99 | 150 | 2 | 10 | 35438 | - | 124.955 | - | - | 2 | 0.900 | mesmo status, df rel 7.2e-01 |
| GMNCASE4 | 175 | 350 | 0 | 11 | 46 | - | 0.713 | - | - | 1 | 0.909 | mesmo status, df rel 3.4e-09 |
| LUKVLI7 | 10000 | 4 | 2 | 6 | 162 | - | 0.764 | - | - | 1 | 0.909 | status difere (SC 1/istop 2), df rel 2.1e-10 |
| MADSSCHJ | 201 | 398 | 0 | 12 | 30 | - | 1.894 | - | - | 1 | 0.921 | mesmo status, df rel 7.5e-15 |
| A0ESDNDL | 20002 | 15002 | 0 | 14 | 18 | - | 7.401 | - | - | 0 | 0.938 | mesmo status, df rel 0.0e+00 |
| DTOC2 | 5994 | 3996 | 0 | 21 | 187 | - | 35.308 | - | - | 1 | 0.943 | mesmo status, df rel 4.5e-05 |
| A0ENDNDL | 20002 | 15002 | 0 | 14 | 19 | - | 7.998 | - | - | 0 | 0.945 | mesmo status, df rel 0.0e+00 |
| GOULDQP3 | 19999 | 9999 | 0 | 5 | 15 | - | 0.196 | - | - | 1 | 0.949 | mesmo status, df rel 1.2e-11 |
| A0ENINDL | 20002 | 15002 | 0 | 13 | 16 | - | 6.533 | - | - | 0 | 0.950 | mesmo status, df rel 0.0e+00 |
| A0ESINDL | 20002 | 15002 | 0 | 15 | 17 | - | 6.831 | - | - | 0 | 0.963 | mesmo status, df rel 0.0e+00 |
| TWIRISM1 | 343 | 313 | 0 | 7 | 287 | - | 1.682 | - | - | 0 | 0.978 | mesmo status, df rel 5.5e-10 |
| A2ESINDL | 20002 | 15002 | 0 | 14 | 16 | - | 6.906 | - | - | 0 | 0.982 | mesmo status, df rel 3.2e-30 |
| A2ENINDL | 20002 | 15002 | 0 | 15 | 19 | - | 8.007 | - | - | 0 | 0.985 | mesmo status, df rel 8.1e-30 |
| HAGER2 | 5000 | 2500 | 0 | 19 | 36 | - | 3.485 | - | - | 1 | 1.034 | mesmo status, df rel 1.0e-09 |
| A5NSSNSM | 2504 | 2004 | 0 | 15 | 107 | - | 1.587 | - | - | 1 | 1.043 | mesmo status, df rel 0.0e+00 |
| A0NSDSDS | 2504 | 2004 | 0 | 15 | 107 | - | 1.431 | - | - | 1 | 1.045 | mesmo status, df rel 0.0e+00 |
| A5NSDSDM | 2504 | 2004 | 0 | 15 | 107 | - | 1.437 | - | - | 1 | 1.050 | mesmo status, df rel 0.0e+00 |
| LEUVEN7 | 360 | 946 | 0 | 21 | 139 | - | 0.877 | - | - | 1 | 1.054 | mesmo status, df rel 6.7e-11 |
| CHAIN | 800 | 401 | 0 | 10 | 2858 | - | 118.585 | - | - | 1 | 1.095 | mesmo status, df rel 1.2e-07 |
| A5ESDNDL | 20002 | 15002 | 0 | 12 | 17 | - | 7.123 | - | - | 0 | 1.132 | mesmo status, df rel 8.2e-30 |
| A5ENDNDL | 20002 | 15002 | 0 | 12 | 16 | - | 6.887 | - | - | 0 | 1.133 | mesmo status, df rel 3.2e-30 |
| STEENBRC | 540 | 126 | 0 | 17 | 988 | - | 2.549 | - | - | 1 | 1.144 | mesmo status, df rel 9.1e-03 |
| LISWET7 | - | - | - | - | - | - | timeout | - | - | 1 | 1.146 | - |
| ORTHREGC | 5005 | 2500 | 0 | 17 | 69 | - | 0.466 | - | - | 1 | 1.148 | mesmo status, df rel 1.0e-09 |
| ORTHREGF | 4805 | 1600 | 0 | 17 | 88 | - | 0.406 | - | - | 1 | 1.148 | mesmo status, df rel 2.1e-09 |
| A5ENINDL | 20002 | 15002 | 0 | 15 | 21 | - | 9.162 | - | - | 0 | 1.153 | mesmo status, df rel 2.3e-31 |
| A2ESDNDL | 20002 | 15002 | 0 | 13 | 17 | - | 7.181 | - | - | 0 | 1.155 | mesmo status, df rel 6.5e-30 |
| LISWET1 | - | - | - | - | - | - | timeout | - | - | 1 | 1.160 | - |
| LUKVLI11 | 9998 | 6664 | 0 | 7 | 46 | - | 0.298 | - | - | 0 | 1.167 | mesmo status, df rel 3.8e-12 |
| CHARDIS1 | 1998 | 999 | 0 | 4 | 116 | - | 10.250 | - | - | 0 | 1.192 | mesmo status, df rel 2.0e-21 |
| LUKVLE1 | 10000 | 9998 | 0 | 14 | 42 | - | 0.396 | - | - | 1 | 1.201 | mesmo status, df rel 6.5e-09 |
| A5ESINDL | 20002 | 15002 | 0 | 14 | 34 | - | 14.737 | - | - | 0 | 1.203 | mesmo status, df rel 4.3e-23 |
| DTOC5 | 9998 | 4999 | 0 | 18 | 50 | - | 9.846 | - | - | 1 | 1.209 | mesmo status, df rel 1.4e-05 |
| A2ENDNDL | 20002 | 15002 | 0 | 15 | 31 | - | 13.802 | - | - | 0 | 1.303 | mesmo status, df rel 8.8e-30 |
| DEGTRIDL | - | - | - | - | - | - | JtJ_nao_cabe | - | - | 1 | 1.349 | - |
| SAWPATH | 581 | 774 | 6 | 18 | 233 | - | 0.657 | - | - | 2 | 1.388 | mesmo status, df rel 9.6e-01 |
| LISWET2 | 2002 | 2000 | 2 | 12 | 2956 | - | 254.081 | - | - | 1 | 1.391 | status difere (SC 1/istop 2), df rel 7.2e-07 |
| LUKVLE6 | 9999 | 4999 | 0 | 5 | 24 | - | 0.296 | - | - | 1 | 1.476 | mesmo status, df rel 1.9e-13 |
| LUKVLE16 | 9997 | 7497 | 0 | 9 | 52 | - | 0.380 | - | - | 1 | 1.484 | mesmo status, df rel 4.7e-01 |
| GRIDNETA | 5144 | 3844 | 0 | 15 | 107 | - | 4.067 | - | - | 1 | 1.513 | mesmo status, df rel 3.7e-07 |
| ACOPR57 | 128 | 388 | 2 | 17 | 3617 | - | 22.194 | - | - | 1 | 1.521 | status difere (SC 1/istop 2), df rel 2.6e-08 |
| LUKVLE11 | 9998 | 6664 | 0 | 16 | 68 | - | 0.443 | - | - | 1 | 1.523 | mesmo status, df rel 7.3e-12 |
| BRIDGEND | - | - | - | - | - | - | timeout | - | - | 1 | 1.547 | - |
| QPBAND | 50000 | 25000 | 0 | 2 | 96 | - | 0.679 | - | - | 0 | 1.585 | mesmo status, df rel 1.5e-16 |
| GRIDNETH | 7564 | 3844 | 0 | 15 | 46 | - | 1.364 | - | - | 1 | 1.601 | mesmo status, df rel 4.0e-08 |
| GRIDNETE | 7564 | 3844 | 0 | 15 | 44 | - | 1.327 | - | - | 1 | 1.603 | mesmo status, df rel 4.1e-08 |
| LUKVLI16 | 9997 | 7497 | 0 | 5 | 164 | - | 1.254 | - | - | 1 | 1.604 | mesmo status, df rel 1.2e-03 |
| HS87 | 6 | 4 | 2 | 9 | 108 | - | 0.187 | - | - | 2 | 1.650 | mesmo status, df rel 2.5e-10 |
| HUES-MOD | 5000 | 2 | 0 | 22 | 36 | - | 9.991 | - | - | 1 | 1.821 | mesmo status, df rel 7.1e-09 |
| SOSQP2 | 5000 | 2501 | 0 | 17 | 350 | - | 63.429 | - | - | 1 | 1.865 | mesmo status, df rel 1.3e-13 |
| QPNBOEI1 | 384 | 440 | 2 | 26 | 2418 | - | 6.483 | - | - | 4 | 1.898 | mesmo status, df rel 1.9e-01 |
| ORTHRDM2 | 8003 | 4000 | 0 | 16 | 50 | - | 0.329 | - | - | 1 | 2.167 | mesmo status, df rel 7.6e-10 |
| EIGENA2 | 2550 | 1275 | 0 | 1 | 4 | - | 0.145 | - | - | 0 | 2.254 | mesmo status, df rel 4.5e-26 |
| HYDROELM | 503 | 1008 | 2 | 7 | 8754 | - | 12.796 | - | - | 1 | 2.262 | status difere (SC 1/istop 2), df rel 2.7e-02 |
| HUESTIS | 5000 | 2 | 0 | 22 | 42 | - | 11.326 | - | - | 1 | 2.271 | mesmo status, df rel 7.1e-09 |
| JJTABEL3 | 3025 | 1650 | 2 | 33 | 1101 | - | 18.939 | - | - | 1 | 2.302 | status difere (SC 1/istop 2), df rel 3.0e-15 |
| GRIDNETG | 5144 | 3844 | 0 | 16 | 114 | - | 5.456 | - | - | 1 | 2.400 | mesmo status, df rel 5.1e-07 |
| LUKVLI2 | 10000 | 4999 | 0 | 4 | 37 | - | 0.600 | - | - | 6 | 2.451 | status difere (SC 6/istop 0), df rel 8.6e-01 |
| GILBERT | 5000 | 1 | 0 | 23 | 82 | - | 12.969 | - | - | 1 | 2.459 | mesmo status, df rel 7.6e-11 |
| UBH5 | 4997 | 3500 | 0 | 19 | 16993 | - | 304.193 | - | - | 1 | 2.464 | mesmo status, df rel 1.9e-08 |
| LUKVLI10 | 10000 | 9998 | 0 | 7 | 115 | - | 0.811 | - | - | 1 | 2.478 | mesmo status, df rel 5.6e-13 |
| GRIDNETD | 5144 | 3844 | 0 | 16 | 117 | - | 4.488 | - | - | 1 | 2.498 | mesmo status, df rel 1.9e-07 |
| HVYCRASH | 4002 | 3000 | 6 | 31 | 187 | - | 2.701 | - | - | 1 | 2.596 | status difere (SC 1/istop 6), df rel 8.8e-08 |
| LISWET11 | - | - | - | - | - | - | timeout | - | - | 1 | 2.614 | - |
| ACOPP300 | 738 | 1422 | 6 | 19 | 52104 | - | 1432.365 | - | - | 2 | 2.636 | mesmo status, df rel 4.8e-02 |
| C-RELOAD | 342 | 284 | 0 | 14 | 1157 | - | 7.291 | - | - | 1 | 2.701 | mesmo status, df rel 2.4e-03 |
| LINCONT | 249 | 419 | 6 | 24 | 10003 | - | 213.643 | - | - | 6 | 2.743 | mesmo status, df rel 0.0e+00 |
| AUG2DC | 20200 | 10000 | 0 | 14 | 42 | - | 0.458 | - | - | 1 | 2.784 | mesmo status, df rel 3.2e-09 |
| TABLE1 | 1584 | 510 | 0 | 30 | 427 | - | 2.244 | - | - | 1 | 2.829 | mesmo status, df rel 0.0e+00 |
| TABLE6 | 1584 | 510 | 0 | 30 | 427 | - | 2.084 | - | - | 1 | 2.901 | mesmo status, df rel 0.0e+00 |
| LISWET10 | - | - | - | - | - | - | timeout | - | - | 2 | 2.912 | - |
| LUKVLI18 | 9997 | 7497 | 2 | 9 | 927 | - | 7.043 | - | - | 1 | 2.966 | status difere (SC 1/istop 2), df rel 5.5e-10 |
| HIE1327D | 1183 | 1443 | 0 | 23 | 123 | - | 1.090 | - | - | 1 | 2.972 | mesmo status, df rel 5.5e-13 |
| READING9 | 10001 | 5000 | 0 | 17 | 346 | - | 57.334 | - | - | 1 | 3.060 | mesmo status, df rel 4.8e-06 |
| LUKVLI6 | 9999 | 4999 | 2 | 5 | 151 | - | 1.579 | - | - | 1 | 3.084 | status difere (SC 1/istop 2), df rel 3.0e-14 |
| CRESC100 | 6 | 200 | 2 | 15 | 3619 | - | 2.164 | - | - | 2 | 3.147 | mesmo status, df rel 9.1e-06 |
| CRESC50 | 6 | 100 | 2 | 16 | 5800 | - | 3.291 | - | - | 2 | 3.225 | mesmo status, df rel 1.1e-03 |
| LUKVLE10 | 10000 | 9998 | 0 | 18 | 50 | - | 0.368 | - | - | 1 | 3.316 | mesmo status, df rel 2.0e-04 |
| GRIDNETC | 7564 | 3844 | 0 | 18 | 277 | - | 3.727 | - | - | 1 | 3.378 | mesmo status, df rel 3.4e-09 |
| LUKVLE2 | 10000 | 4999 | 0 | 6 | 37 | - | 0.613 | - | - | 6 | 3.510 | status difere (SC 6/istop 0), df rel 8.3e-01 |
| ZAMB2 | 3960 | 1440 | 0 | 11 | 806 | - | 3.973 | - | - | 1 | 3.567 | mesmo status, df rel 8.4e-12 |
| STNQP1 | 8193 | 4095 | 0 | 11 | 91 | - | 0.739 | - | - | 1 | 3.580 | mesmo status, df rel 7.5e-10 |
| READING1 | 4001 | 2000 | 2 | 15 | 5597 | - | 67.303 | - | - | 1 | 3.586 | status difere (SC 1/istop 2), df rel 3.5e-12 |
| AUG2D | 20200 | 10000 | 0 | 14 | 46 | - | 0.693 | - | - | 1 | 3.751 | mesmo status, df rel 2.4e-09 |
| TRO4X4 | 63 | 25 | 6 | 21 | 10145 | - | 4.348 | - | - | 6 | 3.861 | mesmo status, df rel 4.5e-03 |
| ORTHRGDM | 10003 | 5000 | 0 | 27 | 74 | - | 0.494 | - | - | 1 | 3.992 | mesmo status, df rel 1.3e-10 |
| HS106 | 8 | 6 | 2 | 21 | 42772 | - | 23.738 | - | - | 6 | 4.358 | mesmo status, df rel 3.1e-01 |
| LUKVLI4 | 10000 | 4999 | 2 | 7 | 140 | - | 2.639 | - | - | 6 | 4.464 | mesmo status, df rel 9.8e-01 |
| AUG2DCQP | 20200 | 10000 | 0 | 12 | 65 | - | 0.704 | - | - | 1 | 4.520 | mesmo status, df rel 2.2e-09 |
| LUKVLE13 | 9998 | 6664 | 0 | 20 | 154 | - | 1.641 | - | - | 1 | 4.533 | mesmo status, df rel 1.1e-09 |
| ORTHREGE | 7506 | 5000 | 2 | 20 | 5514 | - | 21.140 | - | - | 1 | 4.538 | status difere (SC 1/istop 2), df rel 4.2e-01 |
| HANGING | 3588 | 2330 | 2 | 11 | 529 | - | 26.647 | - | - | 1 | 4.551 | status difere (SC 1/istop 2), df rel 1.1e-12 |
| BLOCKQP4 | 10010 | 5001 | 0 | 11 | 125 | - | 61.432 | - | - | 0 | 4.593 | mesmo status, df rel 5.8e-15 |
| LISWET8 | - | - | - | - | - | - | timeout | - | - | 2 | 4.657 | - |
| LUKVLE5 | 10000 | 9996 | 0 | 17 | 69 | - | 0.650 | - | - | 1 | 4.705 | mesmo status, df rel 1.5e-09 |
| GRIDNETF | 7564 | 3844 | 0 | 16 | 268 | - | 3.528 | - | - | 1 | 5.072 | mesmo status, df rel 2.8e-08 |
| SMMPSF | 720 | 263 | 2 | 16 | 4238 | - | 11.444 | - | - | 2 | 5.103 | mesmo status, df rel 7.4e-12 |
| DTOC6 | 10000 | 5000 | 2 | 26 | 231 | - | 22.910 | - | - | 1 | 5.105 | status difere (SC 1/istop 2), df rel 2.6e-07 |
| GRIDNETI | 7564 | 3844 | 0 | 16 | 246 | - | 3.519 | - | - | 1 | 5.117 | mesmo status, df rel 2.8e-08 |
| HIER13 | 2020 | 3313 | 0 | 18 | 39 | - | 0.382 | - | - | 1 | 5.212 | mesmo status, df rel 2.2e-11 |
| LUKVLI15 | 9997 | 7497 | 2 | 16 | 2588 | - | 598.899 | - | - | 0 | 5.256 | status difere (SC 0/istop 2), df rel 4.7e+01 |
| CATENARY | 2999 | 1000 | 0 | 47 | 1222 | - | 24.560 | - | - | 1 | 5.278 | mesmo status, df rel 1.7e-09 |
| BRAINPC3 | 6905 | 6900 | 0 | 5 | 130 | - | 35.985 | - | - | 1 | 5.425 | mesmo status, df rel 1.6e-11 |
| PINENE | 8800 | 8795 | 2 | 19 | 1590 | - | 505.116 | - | - | 1 | 5.653 | status difere (SC 1/istop 2), df rel 2.2e-05 |
| BRAINPC1 | 6905 | 6900 | 0 | 6 | 252 | - | 20.868 | - | - | 0 | 5.723 | mesmo status, df rel 9.5e-12 |
| LUKVLE4 | 10000 | 4999 | 2 | 7 | 140 | - | 2.702 | - | - | 6 | 5.808 | mesmo status, df rel 1.0e+00 |
| BRAINPC5 | 6905 | 6900 | 0 | 5 | 310 | - | 85.783 | - | - | 1 | 5.848 | mesmo status, df rel 5.9e-10 |
| ORTHREGA | 8197 | 4096 | 2 | 20 | 151 | - | 0.805 | - | - | 1 | 5.884 | status difere (SC 1/istop 2), df rel 2.6e-10 |
| LEUVEN1 | 1510 | 2220 | 2 | 27 | 26225 | - | 1123.260 | - | - | 2 | 5.906 | mesmo status, df rel 6.6e-07 |
| STNQP2 | 8193 | 4095 | 0 | 11 | 239 | - | 1.373 | - | - | 1 | 5.989 | mesmo status, df rel 1.7e-11 |
| MPC7 | - | - | - | - | - | - | timeout | - | - | 2 | 6.018 | - |
| STCQP1 | 8193 | 4095 | 0 | 24 | 149 | - | 2.410 | - | - | 1 | 6.079 | mesmo status, df rel 1.7e-09 |
| BRAINPC4 | 6905 | 6900 | 0 | 5 | 1198 | - | 242.541 | - | - | 1 | 6.082 | mesmo status, df rel 8.5e-12 |
| NGONE | 197 | 5048 | 0 | 7 | 870 | - | 4.880 | - | - | 1 | 6.126 | mesmo status, df rel 1.4e-04 |
| MPC13 | - | - | - | - | - | - | timeout | - | - | 2 | 6.234 | - |
| LISWET9 | - | - | - | - | - | - | timeout | - | - | 1 | 6.323 | - |
| MPC14 | - | - | - | - | - | - | timeout | - | - | 2 | 6.509 | - |
| MPC9 | - | - | - | - | - | - | timeout | - | - | 2 | 6.661 | - |
| MPC12 | - | - | - | - | - | - | timeout | - | - | 2 | 6.678 | - |
| BRAINPC0 | 6905 | 6900 | 0 | 5 | 148 | - | 39.608 | - | - | 1 | 6.751 | mesmo status, df rel 8.2e-11 |
| BRAINPC7 | 6905 | 6900 | 0 | 5 | 163 | - | 40.553 | - | - | 1 | 6.804 | mesmo status, df rel 8.1e-11 |
| RDW2D52U | 130050 | 65025 | 0 | 6 | 8 | - | 20.556 | - | - | 1 | 6.844 | mesmo status, df rel 6.9e-07 |
| MINPERM | 1113 | 1033 | 0 | 7 | 30 | - | 0.164 | - | - | 1 | 6.929 | mesmo status, df rel 2.6e-11 |
| A4X12 | 115 | 385 | 2 | 21 | 25459 | - | 151.135 | - | - | 2 | 6.951 | mesmo status, df rel 1.1e-02 |
| BLOCKQP3 | 10010 | 5001 | 0 | 11 | 6554 | - | 563.431 | - | - | 1 | 7.099 | mesmo status, df rel 3.3e-15 |
| ORTHRDS2 | 5003 | 2500 | 2 | 35 | 367 | - | 1.804 | - | - | 2 | 7.181 | mesmo status, df rel 1.3e-03 |
| LUKVLI17 | 9997 | 7497 | 2 | 6 | 4844 | - | 46.682 | - | - | 1 | 7.206 | status difere (SC 1/istop 2), df rel 5.3e-13 |
| LUKVLE7 | 10000 | 4 | 2 | 6 | 1776 | - | 5.159 | - | - | 1 | 7.260 | status difere (SC 1/istop 2), df rel 8.8e+00 |
| LUKVLE12 | 9997 | 7497 | 6 | 21 | 297 | - | 13.035 | - | - | 6 | 7.269 | mesmo status, df rel 1.3e-01 |
| MPC15 | - | - | - | - | - | - | timeout | - | - | 2 | 7.270 | - |
| MPC6 | - | - | - | - | - | - | timeout | - | - | 2 | 7.413 | - |
| BRAINPC6 | 6905 | 6900 | 0 | 5 | 1946 | - | 339.216 | - | - | 1 | 7.421 | mesmo status, df rel 5.7e-04 |
| SSNLBEAM | 3001 | 2000 | 2 | 17 | 22545 | - | 1185.860 | - | - | 1 | 7.558 | status difere (SC 1/istop 2), df rel 4.9e-09 |
| MPC8 | - | - | - | - | - | - | timeout | - | - | 2 | 7.582 | - |
| PORTSQP | - | - | - | - | - | - | JtJ_nao_cabe | - | - | 1 | 7.666 | - |
| HADAMARD | 401 | 1010 | 2 | 19 | 20049 | - | 73.666 | - | - | 1 | 7.732 | status difere (SC 1/istop 2), df rel 1.3e+00 |
| BRAINPC8 | 6905 | 6900 | 0 | 5 | 292 | - | 68.386 | - | - | 1 | 7.837 | mesmo status, df rel 3.2e-13 |
| A0NSDSDL | 25004 | 20004 | 0 | 15 | 24 | - | 36.559 | - | - | 0 | 7.865 | mesmo status, df rel 0.0e+00 |
| POLYGON | 198 | 5049 | 0 | 9 | 2552 | - | 13.193 | - | - | 0 | 8.358 | mesmo status, df rel 1.6e-03 |
| STCQP2 | 8193 | 4095 | 0 | 16 | 82 | - | 0.983 | - | - | 1 | 8.773 | mesmo status, df rel 4.0e-10 |
| AUG2DQP | 20200 | 10000 | 0 | 12 | 53 | - | 0.910 | - | - | 1 | 8.806 | mesmo status, df rel 2.4e-09 |
| MINC44 | 1103 | 1032 | 0 | 12 | 1008 | - | 4.104 | - | - | 1 | 8.862 | mesmo status, df rel 6.8e-11 |
| HYDROELL | 1007 | 2016 | 2 | 7 | 2017 | - | 2.827 | - | - | 2 | 8.892 | mesmo status, df rel 3.7e-02 |
| BRAINPC9 | 6905 | 6900 | 0 | 5 | 299 | - | 94.737 | - | - | 1 | 8.960 | mesmo status, df rel 1.8e-10 |
| PRIMAL4 | 1489 | 75 | 0 | 4 | 105 | - | 1.548 | - | - | 1 | 9.499 | mesmo status, df rel 3.0e-11 |
| ROTDISC | - | - | - | - | - | - | timeout | - | - | 1 | 9.671 | - |
| EIGENACO | 2550 | 1275 | 0 | 2 | 7 | - | 1.236 | - | - | 0 | 10.258 | mesmo status, df rel 3.1e-19 |
| ACOPR118 | 344 | 844 | 2 | 7 | 11162 | - | 173.230 | - | - | 1 | 10.322 | status difere (SC 1/istop 2), df rel 4.4e-08 |
| TRO3X3 | 30 | 13 | 6 | 22 | 5176 | - | 1.687 | - | - | 6 | 10.668 | mesmo status, df rel 3.1e-02 |
| MPC16 | - | - | - | - | - | - | timeout | - | - | 2 | 10.773 | - |
| AUG3DC | 27543 | 8000 | 0 | 16 | 34 | - | 0.379 | - | - | 1 | 10.971 | mesmo status, df rel 5.3e-09 |
| MPC2 | - | - | - | - | - | - | timeout | - | - | 2 | 10.996 | - |
| TRO6X2 | 45 | 21 | 6 | 25 | 402 | - | 0.321 | - | - | 6 | 11.720 | mesmo status, df rel 4.2e+00 |
| RDW2D52F | 130050 | 65025 | 0 | 6 | 854 | - | 1300.855 | - | - | 1 | 12.100 | mesmo status, df rel 6.0e-04 |
| RDW2D52B | - | - | - | - | - | - | timeout | - | - | 1 | 12.130 | - |
| READING3 | 4002 | 2001 | 2 | 9 | 16680 | - | 647.695 | - | - | 2 | 12.486 | mesmo status, df rel 4.5e-06 |
| A0NNDNDL | 25004 | 20004 | 0 | 18 | 59 | - | 223.185 | - | - | 0 | 12.876 | mesmo status, df rel 0.0e+00 |
| NCVXQP5 | 10000 | 2500 | 2 | 16 | 506 | - | 1.882 | - | - | 1 | 12.962 | status difere (SC 1/istop 2), df rel 2.9e-04 |
| MPC5 | - | - | - | - | - | - | timeout | - | - | 2 | 13.134 | - |
| HIER133D | 2197 | 3549 | 0 | 19 | 120 | - | 1.014 | - | - | 1 | 13.166 | mesmo status, df rel 4.9e-13 |
| HIER133E | 2197 | 3549 | 0 | 19 | 109 | - | 1.000 | - | - | 1 | 13.169 | mesmo status, df rel 4.6e-13 |
| HIER133A | 2197 | 3549 | 0 | 19 | 116 | - | 1.005 | - | - | 1 | 13.170 | mesmo status, df rel 4.3e-13 |
| MPC11 | - | - | - | - | - | - | timeout | - | - | 2 | 13.268 | - |
| BLOCKQP5 | 10010 | 5001 | 0 | 12 | 3202 | - | 393.818 | - | - | 1 | 13.326 | mesmo status, df rel 8.0e-08 |
| GASOIL | 10401 | 10398 | 0 | 13 | 1280 | - | 454.989 | - | - | 1 | 13.436 | mesmo status, df rel 3.7e-08 |
| LUKVLE14 | 9998 | 6664 | 2 | 21 | 961 | - | 7.182 | - | - | 2 | 13.473 | mesmo status, df rel 4.6e-10 |
| MARINE | 11215 | 11192 | 6 | 30 | 6635 | - | 80.111 | - | - | 2 | 13.507 | mesmo status, df rel 3.1e+02 |
| BRAINPC2 | - | - | - | - | - | - | timeout | - | - | 1 | 13.710 | - |
| POWELL20 | 5000 | 5000 | 2 | 37 | 6487 | - | 547.572 | - | - | 1 | 13.740 | status difere (SC 1/istop 2), df rel 3.0e-09 |
| ORBIT2 | 2692 | 2097 | 2 | 19 | 2655 | - | 198.958 | - | - | 2 | 14.412 | mesmo status, df rel 7.6e-08 |
| AUG3DCQP | 27543 | 8000 | 0 | 12 | 72 | - | 0.663 | - | - | 1 | 14.532 | mesmo status, df rel 6.9e-09 |
| NCVXQP4 | 10000 | 2500 | 2 | 14 | 528 | - | 1.835 | - | - | 1 | 14.720 | status difere (SC 1/istop 2), df rel 7.6e-06 |
| NCVXQP6 | 10000 | 2500 | 2 | 26 | 576 | - | 4.648 | - | - | 1 | 15.488 | status difere (SC 1/istop 2), df rel 5.3e-04 |
| ACOPR300 | 738 | 2022 | 2 | 12 | 19485 | - | 737.145 | - | - | 2 | 15.705 | mesmo status, df rel 2.2e-04 |
| SNAKE | 2 | 2 | 6 | 22 | 100011 | - | 40.464 | - | - | 4 | 15.853 | mesmo status, df rel 1.0e+00 |
| SREADIN3 | 4002 | 2001 | 2 | 10 | 22529 | - | 238.319 | - | - | 1 | 16.057 | status difere (SC 1/istop 2), df rel 5.3e-12 |
