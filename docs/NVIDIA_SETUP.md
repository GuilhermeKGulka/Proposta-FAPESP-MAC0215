# Ambiente da máquina NVIDIA

Este é o ambiente da máquina NVIDIA (RTX 5070 Ti, Blackwell `sm_120`, Ubuntu 24.04, gfortran 13.3), acessada por SSH. Está registrado em 14/12/2026.

## Pilha

| Peça | Versão | Onde | Observação |
|---|---|---|---|
| Driver | 595.112.07 | sistema | aceita até CUDA 13.2 |
| CUDA Toolkit | **12.9** (o 12.6 continua instalado) | `/usr/local/cuda` → `/etc/alternatives/cuda` → `cuda-12.9` | **o mínimo para a RTX 5070 Ti é o 12.8** (ver abaixo) |
| HIP (cabeçalhos, `hipcc`) | 5.7.1 | pacotes do Ubuntu (`hipcc`, `libamdhip64-dev`), `/usr/bin/hipcc` | |
| `hipcc-nv` | — | `~/hip-nv/bin/hipcc-nv` | wrapper do `/usr/bin/hipcc`, usado como `CMAKE_CXX_COMPILER` no hipSPARSE/hipBLAS. Passa `-fPIC`/`-fvisibility*` ao `nvcc` com `-Xcompiler`, `-Wl,*` com `-Xlinker`, e descarta as flags de warning (`-W*`, `-pedantic`), que o `nvcc` não conhece |
| hipSPARSE | tag `rocm-6.3.0` | fonte em `~/hipSPARSE`, instalado em `~/hip-nv` | CMake com `HIP_PLATFORM=nvidia` e `CMAKE_CXX_COMPILER=~/hip-nv/bin/hipcc-nv` |
| hipBLAS | `rocm-6.3.0` + 127 commits | fonte em `~/hipBLAS`, instalado em `~/hip-nv` | CMake com `USE_CUDA=ON` |
| hipBLAS-common | `rocm-6.3.3` | fonte em `~/hipBLAS-common`, instalado em `~/hip-nv` | |
| hipfort | sem tag | `~/hipfort` | backend `nvptx`, compilado com o gfortran da máquina |

As bibliotecas de `~/hip-nv` ligam `libcusparse.so.12`/`libcublas.so.12`/`libcudart.so.12` por `/usr/local/cuda/lib64`. Por isso a troca de um CUDA 12.x por outro não exige recompilá-las.

## Por que o CUDA 12.9 (e não o 12.6, nem o 13)

- **CUDA 12.6:** não conhece a `sm_120`. O cuSPARSE e o cuBLAS não trazem código para a placa, e o driver compila os kernels a partir do PTX na primeira chamada, dentro do `t_solve`.
  - **Custo medido** (Algencan-CG, 14/12): ~6 s a mais por execução. O AUG3DQP levou 7,8 s na GPU.
  - Com `CUDA_MODULE_LOADING=EAGER`, a compilação de tudo nem terminou.
- **CUDA 12.9:** com ele, o AUG3DQP cai para 0,81 s. Tempos da GPU no teste curto (`t_solve`, sem aceleração, `semdiag`):

  | | AUG3DQP | CBS | BTS4 |
  |---|---|---|---|
  | NVIDIA, CUDA 12.6 | 7,79 s | 6,33 s | 11,6 s |
  | NVIDIA, CUDA 12.9 | 0,81 s | 2,78 s | 4,74 s |
  | AMD RX 9070 XT (11/12) | 0,64 s | 1,86 s | 3,83 s |

  A CPU repete a rodada `pc_semdiag` de 11/12 nos três problemas: mesmo `istop`, mesmas iterações e o mesmo `f`.
- **CUDA 13:** as bibliotecas mudam para `.so.13`, o que obriga a recompilar tudo. Além disso, há relatos de que o HIP para NVIDIA não compila com ele (ROCm/hip #3908, ROCm/rocm-systems #18018).

## Instalação do CUDA 12.9 (feita em 14/12)

```bash
wget https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb
sudo dpkg -i cuda-keyring_1.1-1_all.deb && sudo apt update
sudo apt install cuda-toolkit-12-9     # so o toolkit; nao instalar "cuda" nem "cuda-drivers" (trocam o driver)
ls -la /etc/alternatives/cuda          # deve apontar para /usr/local/cuda-12.9
```

Para voltar ao 12.6: `sudo update-alternatives --config cuda`.

## Ambiente para compilar e rodar

```bash
cd <repo>/algencan-cg-gpu
source ../env_cutest.sh
export CMAKE_PREFIX_PATH="$HOME/hip-nv:$HOME/hipfort"   # separador ':' na variavel de ambiente
export PRESET=nvidia                                    # run-bench.sh usa nvidia-medicao
```

- **`--offload-arch`:** não passar no `KERNEL_FLAGS`; na NVIDIA, a forma é `-arch`.
- **Compilar para `sm_120`:** com o 12.9, passe `KERNEL_FLAGS=-arch=sm_120` ao `run-bench.sh`, que o repassa ao CMake. O `hipcc` entrega a flag ao `nvcc`. **[NÃO VERIFICADO]** pelo `hipcc` 5.7.
- **HSL e BLAS:** não estão instaladas nessa máquina. Por isso, só com `-DALGENCAN_ACEL=OFF`, o padrão do `run-bench.sh`.

## Pendências [ABERTO]

- **Unificar a pilha HIP:** hoje são HIP 5.7 com hipSPARSE/hipBLAS 6.3. O ideal é um release só, coerente com o ROCm da máquina AMD.
  - Pela documentação do HIP 6.4, o HIP para NVIDIA sai de `clr`, `hip` e `hipother` (`-DHIP_PLATFORM=nvidia -DCLR_BUILD_HIP=ON -DHIPNV_DIR=$HIP_OTHER/hipnv`). A documentação não diz de onde vem o `hipcc` nem quais versões do CUDA são suportadas.
  - Só depois da rodada do benchmark, numa pasta nova, mantendo a atual.
- **Registrar** a origem do hipfort.
