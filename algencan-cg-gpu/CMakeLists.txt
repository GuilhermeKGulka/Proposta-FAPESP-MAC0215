cmake_minimum_required(VERSION 3.21)
# Algencan 4.0.0 com o subproblema resolvido pelo Gencan com CG (CPU ou GPU).
# Os fontes do Gencan (lssit, cgm, gencan, e a parte GPU) vem de
# ../gencan-cg-standalone-gpu/sources, sem copia; os do Algencan (algencan,
# feasgencan, memev) estao em sources/, adaptados (CHANGELOG.md).
project(algencan_cg LANGUAGES Fortran)

set(GENCAN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../gencan-cg-standalone-gpu/sources"
    CACHE PATH "fontes do Gencan com CG/GPU")

# ---- opcoes (as mesmas do gencan-cg-standalone-gpu) ---------------------------
set(GENCAN_GPU "AUTO" CACHE STRING "Suporte a GPU: AUTO | ON | OFF")
set_property(CACHE GENCAN_GPU PROPERTY STRINGS AUTO ON OFF)
if(NOT GENCAN_GPU MATCHES "^(AUTO|ON|OFF)$")
  message(FATAL_ERROR "GENCAN_GPU deve ser AUTO, ON ou OFF (recebido: '${GENCAN_GPU}')")
endif()
option(GENCAN_TIMING "Contadores de tempo da medicao de desempenho" OFF)
set(HIP_PLATFORM "amd" CACHE STRING "Backend HIP: amd | nvidia")
set_property(CACHE HIP_PLATFORM PROPERTY STRINGS amd nvidia)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-ffree-line-length-none>)
endif()
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpu)

if(GENCAN_TIMING)
  set(TIMING_DEF GENCAN_TIMING)
else()
  set(TIMING_DEF "")
endif()

set(GENCAN_SRCS ${GENCAN_DIR}/lssit.f90 ${GENCAN_DIR}/cgm.f90 ${GENCAN_DIR}/gencan.f90)
set(ALG_SRCS sources/memev.f90 sources/feasgencan.f90 sources/algencan.f90)
set_source_files_properties(${GENCAN_SRCS} ${ALG_SRCS} cutest/algencanma.f90
  PROPERTIES Fortran_PREPROCESS ON)

# ---- Algencan CPU (sempre) ----------------------------------------------------
add_library(algencan_cpu_lib STATIC ${GENCAN_SRCS} ${ALG_SRCS})
target_compile_definitions(algencan_cpu_lib PRIVATE ${TIMING_DEF})
set_target_properties(algencan_cpu_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/cpu)
target_include_directories(algencan_cpu_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/cpu)

# ---- deteccao do backend GPU (copia do gencan-cg-standalone-gpu/CMakeLists.txt) ----
set(GPU_ENABLED FALSE)
set(_gpu_missing)
if(NOT GENCAN_GPU STREQUAL "OFF")
  if(HIP_PLATFORM STREQUAL "amd")
    set(HIPFORT_BACKEND amdgcn)
  elseif(HIP_PLATFORM STREQUAL "nvidia")
    set(HIPFORT_BACKEND nvptx)
  else()
    message(FATAL_ERROR "HIP_PLATFORM deve ser 'amd' ou 'nvidia' (recebido: '${HIP_PLATFORM}')")
  endif()
  set(ENV{HIP_PLATFORM} "${HIP_PLATFORM}")

  include(CheckLanguage)
  check_language(CXX)
  if(CMAKE_CXX_COMPILER)
    enable_language(CXX)
  else()
    list(APPEND _gpu_missing "compilador C++")
  endif()

  get_filename_component(_fc_name "${CMAKE_Fortran_COMPILER}" NAME)
  set(_fc_dirs "${_fc_name}")
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    list(APPEND _fc_dirs gfortran f95)
  endif()
  list(REMOVE_DUPLICATES _fc_dirs)
  set(_mod_suffixes)
  set(_lib_suffixes)
  foreach(d IN LISTS _fc_dirs)
    list(APPEND _mod_suffixes include/fortran/${d}/hipfort/${HIPFORT_BACKEND})
    list(APPEND _lib_suffixes lib/fortran/${d})
  endforeach()
  list(APPEND _mod_suffixes include/hipfort/${HIPFORT_BACKEND})
  list(APPEND _lib_suffixes lib lib64)
  find_path(HIPFORT_MOD_DIR hipfort_hipsparse.mod
    HINTS ENV HIPFORT_ROOT ${HIPFORT_ROOT}
    PATH_SUFFIXES ${_mod_suffixes})
  find_library(HIPFORT_LIB NAMES hipfort-${HIPFORT_BACKEND}
    HINTS ENV HIPFORT_ROOT ${HIPFORT_ROOT}
    PATH_SUFFIXES ${_lib_suffixes})
  if(NOT HIPFORT_MOD_DIR OR NOT HIPFORT_LIB)
    list(APPEND _gpu_missing "hipfort (backend ${HIPFORT_BACKEND}, use -DHIPFORT_ROOT=... ou -DHIPFORT_MOD_DIR/-DHIPFORT_LIB)")
  endif()

  set(_backend_libs)
  if(HIP_PLATFORM STREQUAL "amd")
    if(CMAKE_CXX_COMPILER)
      foreach(pkg hip hipsparse hipblas)
        find_package(${pkg} QUIET)
        if(NOT ${pkg}_FOUND)
          list(APPEND _gpu_missing "${pkg} (ROCm, use -DCMAKE_PREFIX_PATH=/opt/rocm)")
        endif()
      endforeach()
      set(_backend_libs hip::host roc::hipsparse roc::hipblas)
    endif()
  else()
    find_package(CUDAToolkit QUIET)
    if(NOT CUDAToolkit_FOUND)
      list(APPEND _gpu_missing "CUDA Toolkit (use -DCUDAToolkit_ROOT=...)")
    endif()
    foreach(lib hipsparse hipblas)
      if(CMAKE_CXX_COMPILER)
        find_package(${lib} QUIET)
      endif()
      if(TARGET roc::${lib})
        list(APPEND _backend_libs roc::${lib})
      else()
        find_library(${lib}_LIB NAMES ${lib}
          HINTS ENV HIPFORT_ROOT ${HIPFORT_ROOT} PATH_SUFFIXES lib lib64)
        if(${lib}_LIB)
          list(APPEND _backend_libs ${${lib}_LIB})
        else()
          list(APPEND _gpu_missing "${lib} compilado para CUDA")
        endif()
      endif()
    endforeach()
    list(APPEND _backend_libs CUDA::cudart CUDA::cusparse CUDA::cublas)
  endif()

  find_program(HIPCC NAMES hipcc HINTS /opt/rocm PATH_SUFFIXES bin)
  if(NOT HIPCC)
    list(APPEND _gpu_missing "hipcc")
  endif()

  if(_gpu_missing)
    list(JOIN _gpu_missing "\n  - " _msg)
    if(GENCAN_GPU STREQUAL "ON")
      message(FATAL_ERROR "GENCAN_GPU=ON, mas falta (backend ${HIP_PLATFORM}):\n  - ${_msg}")
    endif()
    message(WARNING "GPU desligada (GENCAN_GPU=AUTO, backend ${HIP_PLATFORM}); falta:\n  - ${_msg}\n"
                    "Compilando so a versao CPU.")
  else()
    set(GPU_ENABLED TRUE)
  endif()
endif()

# ---- Algencan GPU -------------------------------------------------------------
if(GPU_ENABLED)
  add_library(hipfort_backend INTERFACE)
  target_include_directories(hipfort_backend INTERFACE ${HIPFORT_MOD_DIR})
  target_link_libraries(hipfort_backend INTERFACE ${HIPFORT_LIB} ${_backend_libs})

  set(KERNEL_FLAGS "" CACHE STRING "flags extras do hipcc (ex.: --offload-arch=gfx1201)")
  separate_arguments(_kernel_flags NATIVE_COMMAND "${KERNEL_FLAGS}")
  set(KERNEL_OBJ ${CMAKE_BINARY_DIR}/cgm_kernels.o)
  add_custom_command(OUTPUT ${KERNEL_OBJ}
    COMMAND ${CMAKE_COMMAND} -E env HIP_PLATFORM=${HIP_PLATFORM}
            ${HIPCC} -O3 ${_kernel_flags} -c ${GENCAN_DIR}/cgm_kernels.cpp -o ${KERNEL_OBJ}
    DEPENDS ${GENCAN_DIR}/cgm_kernels.cpp VERBATIM)
  set_source_files_properties(${KERNEL_OBJ} PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)
  add_library(kernels STATIC ${KERNEL_OBJ})
  set_target_properties(kernels PROPERTIES LINKER_LANGUAGE Fortran)
  target_link_libraries(kernels PUBLIC hipfort_backend stdc++)

  add_library(hsgen STATIC ${GENCAN_DIR}/hipsparse_generic.f90)
  target_link_libraries(hsgen PUBLIC hipfort_backend)
  target_include_directories(hsgen PUBLIC ${CMAKE_BINARY_DIR}/mod/gpu)

  # mesmos fontes da versao CPU, com -DGENCAN_GPU, mais a Hessiana e o CG na GPU
  add_library(algencan_gpu_lib STATIC ${GENCAN_SRCS} ${GENCAN_DIR}/lssit_gpu.f90
              ${GENCAN_DIR}/cgm_gpu.f90 ${ALG_SRCS})
  target_compile_definitions(algencan_gpu_lib PRIVATE GENCAN_GPU ${TIMING_DEF})
  set_target_properties(algencan_gpu_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gencan_gpu)
  target_include_directories(algencan_gpu_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/gencan_gpu)
  target_link_libraries(algencan_gpu_lib PUBLIC hsgen kernels hipfort_backend)
endif()

# ---- CUTEst: decodifica o problema e linka libcutest ------------------------------
set(CUTEST_ENABLED TRUE)
set(_cutest_missing)
foreach(v CUTEST SIFDECODE MASTSIF MYARCH)
  if(NOT DEFINED ENV{${v}})
    set(CUTEST_ENABLED FALSE)
    list(APPEND _cutest_missing ${v})
  endif()
endforeach()

if(CUTEST_ENABLED)
  # -DPROBLEM=NOME[:PARAM=valor,...], como no gencan-cg-standalone-gpu
  set(PROBLEM "HS10" CACHE STRING "Problema CUTEst [:PARAM=valor,...]")
  set(_pparams "")
  if(PROBLEM MATCHES "^([^:]+):(.+)$")
    set(PROBLEM_NAME "${CMAKE_MATCH_1}")
    string(REPLACE "," ";" _pparams "${CMAKE_MATCH_2}")
  else()
    set(PROBLEM_NAME "${PROBLEM}")
  endif()
  set(SIF_FILE "$ENV{MASTSIF}/${PROBLEM_NAME}.SIF")
  if(NOT EXISTS "${SIF_FILE}")
    message(FATAL_ERROR "Arquivo SIF nao encontrado: ${SIF_FILE}")
  endif()

  set(SIF_DECODE_FILE "${SIF_FILE}")
  if(_pparams)
    file(READ "${SIF_FILE}" _sif)
    foreach(_kv IN LISTS _pparams)
      if(NOT _kv MATCHES "^([A-Za-z0-9_]+)=([^=]+)$")
        message(FATAL_ERROR "Parametro do SIF invalido em PROBLEM=${PROBLEM}: '${_kv}' (use NOME=valor)")
      endif()
      set(_nm "${CMAKE_MATCH_1}")
      set(_val "${CMAKE_MATCH_2}")
      string(REGEX REPLACE "\n ([IR]E +${_nm} +[^\n]*\\$-PARAMETER)" "\n*\\1" _sif "${_sif}")
      string(REGEX MATCH "\n\\*([IR]E) +${_nm} +[^\n]*\\$-PARAMETER[^\n]*" _first "${_sif}")
      if(NOT _first)
        message(FATAL_ERROR "Parametro ${_nm} nao encontrado em ${SIF_FILE}")
      endif()
      set(_type "${CMAKE_MATCH_1}")
      string(FIND "${_sif}" "${_first}" _pos)
      string(LENGTH "${_first}" _len)
      math(EXPR _fim "${_pos} + ${_len}")
      string(SUBSTRING "${_sif}" 0 ${_pos} _antes)
      string(SUBSTRING "${_sif}" ${_fim} -1 _depois)
      set(_sif "${_antes}\n ${_type} ${_nm}                   ${_val}            \$-PARAMETER (PROBLEM=${PROBLEM})${_depois}")
    endforeach()
    set(SIF_DECODE_FILE "${CMAKE_BINARY_DIR}/sif/${PROBLEM_NAME}.SIF")
    file(WRITE "${SIF_DECODE_FILE}" "${_sif}")
  endif()

  find_library(CUTEST_LIB NAMES cutest REQUIRED
    PATHS "$ENV{CUTEST}/objects/$ENV{MYARCH}/double" NO_DEFAULT_PATH)
  set(CUTEST_MOD_DIR "$ENV{CUTEST}/modules/$ENV{MYARCH}/double")

  if(NOT "${CUTEST_DECODED}" STREQUAL "${PROBLEM}" OR NOT EXISTS "${CMAKE_BINARY_DIR}/ELFUN.f")
    file(REMOVE "${CMAKE_BINARY_DIR}/ELFUN.f" "${CMAKE_BINARY_DIR}/GROUP.f" "${CMAKE_BINARY_DIR}/RANGE.f"
                "${CMAKE_BINARY_DIR}/EXTER.f" "${CMAKE_BINARY_DIR}/OUTSDIF.d" "${CMAKE_BINARY_DIR}/AUTOMAT.d")
    message(STATUS "sifdecoder ${PROBLEM}")
    execute_process(COMMAND "$ENV{SIFDECODE}/bin/sifdecoder" "${SIF_DECODE_FILE}"
      WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
      RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
    if(NOT _rc EQUAL 0 OR NOT EXISTS "${CMAKE_BINARY_DIR}/ELFUN.f")
      set(CUTEST_DECODED "" CACHE INTERNAL "")
      message(FATAL_ERROR "sifdecoder falhou para ${PROBLEM} (codigo ${_rc}):\n${_out}\n${_err}")
    endif()
    set(CUTEST_DECODED "${PROBLEM}" CACHE INTERNAL "problema decodificado")
  endif()

  set(DECODED_SRCS "${CMAKE_BINARY_DIR}/ELFUN.f" "${CMAKE_BINARY_DIR}/GROUP.f" "${CMAKE_BINARY_DIR}/RANGE.f")
  if(EXISTS "${CMAKE_BINARY_DIR}/EXTER.f")
    list(APPEND DECODED_SRCS "${CMAKE_BINARY_DIR}/EXTER.f")
  endif()

  add_executable(algencan_cpu cutest/algencanma.f90 ${DECODED_SRCS})
  target_include_directories(algencan_cpu PRIVATE "${CUTEST_MOD_DIR}")
  target_link_libraries(algencan_cpu PRIVATE algencan_cpu_lib ${CUTEST_LIB})
  target_compile_definitions(algencan_cpu PRIVATE ${TIMING_DEF})

  if(GPU_ENABLED)
    add_executable(algencan_gpu cutest/algencanma.f90 ${DECODED_SRCS})
    target_include_directories(algencan_gpu PRIVATE "${CUTEST_MOD_DIR}")
    target_link_libraries(algencan_gpu PRIVATE algencan_gpu_lib ${CUTEST_LIB})
    target_compile_definitions(algencan_gpu PRIVATE ${TIMING_DEF})
  endif()

  # J^T J sem montar (-DALGENCAN_JTJV): o evalhal entrega so H_L e o J vai para o
  # lssit (modo nao comprimido); CPU (computetruehv de referencia) e GPU
  add_library(algencan_cpujv_lib STATIC ${GENCAN_SRCS} ${ALG_SRCS})
  target_compile_definitions(algencan_cpujv_lib PRIVATE ALGENCAN_JTJV ${TIMING_DEF})
  set_target_properties(algencan_cpujv_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/cpujv)
  target_include_directories(algencan_cpujv_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/cpujv)
  add_executable(algencan_cpujv cutest/algencanma.f90 ${DECODED_SRCS})
  target_include_directories(algencan_cpujv PRIVATE "${CUTEST_MOD_DIR}")
  set_target_properties(algencan_cpujv PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/cpujv_exe)
  target_link_libraries(algencan_cpujv PRIVATE algencan_cpujv_lib ${CUTEST_LIB})
  target_compile_definitions(algencan_cpujv PRIVATE ALGENCAN_JTJV ${TIMING_DEF})
  if(GPU_ENABLED)
    add_library(algencan_gpujv_lib STATIC ${GENCAN_SRCS} ${GENCAN_DIR}/lssit_gpu.f90
                ${GENCAN_DIR}/cgm_gpu.f90 ${ALG_SRCS})
    target_compile_definitions(algencan_gpujv_lib PRIVATE GENCAN_GPU ALGENCAN_JTJV ${TIMING_DEF})
    set_target_properties(algencan_gpujv_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpujv)
    target_include_directories(algencan_gpujv_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/gpujv)
    target_link_libraries(algencan_gpujv_lib PUBLIC hsgen kernels hipfort_backend)
    add_executable(algencan_gpujv cutest/algencanma.f90 ${DECODED_SRCS})
    target_include_directories(algencan_gpujv PRIVATE "${CUTEST_MOD_DIR}")
    set_target_properties(algencan_gpujv PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpujv_exe)
    target_link_libraries(algencan_gpujv PRIVATE algencan_gpujv_lib ${CUTEST_LIB})
    target_compile_definitions(algencan_gpujv PRIVATE ALGENCAN_JTJV ${TIMING_DEF})
  endif()

  # referencia: o mesmo driver ligado ao Algencan 4.0.0 original com MA57. So existe
  # se a libalgencan.a e a libhsl.a ja tiverem sido compiladas (PLANO 7.6); a HSL
  # nao vai para o git.
  set(ALGENCAN_REF_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../algencan-4.0.0/algencan-4.0.0/sources"
      CACHE PATH "fontes compilados do Algencan 4.0.0 original (com MA57)")
  if(EXISTS "${ALGENCAN_REF_DIR}/algencan/lib/libalgencan.a" AND
     EXISTS "${ALGENCAN_REF_DIR}/hsl/lib/libhsl.a")
    find_library(REF_BLAS_LIB NAMES blas openblas
                 HINTS "${ALGENCAN_REF_DIR}/blas/lib" REQUIRED)
    add_executable(algencan_ma57 cutest/algencanma.f90 ${DECODED_SRCS})
    target_include_directories(algencan_ma57 PRIVATE "${CUTEST_MOD_DIR}"
                               "${ALGENCAN_REF_DIR}/algencan/inc")
    set_target_properties(algencan_ma57 PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/ma57)
    target_link_libraries(algencan_ma57 PRIVATE "${ALGENCAN_REF_DIR}/algencan/lib/libalgencan.a"
                          ${CUTEST_LIB} "${ALGENCAN_REF_DIR}/hsl/lib/libhsl.a" ${REF_BLAS_LIB})
    target_compile_definitions(algencan_ma57 PRIVATE ALGENCAN_REF ${TIMING_DEF})
    message(STATUS "Algencan-CG: referencia MA57 ligada (algencan_ma57)")

    # Algencan-CG CPU com Newton-KKT e J^T J sem montar: o par de CPU do
    # algencan_gpunkjv (mesmo algoritmo, CG na CPU)
    add_library(algencan_cpunkjv_lib STATIC ${GENCAN_SRCS} sources/memev.f90
                "${ALGENCAN_REF_DIR}/algencan/lss.f90" "${ALGENCAN_REF_DIR}/algencan/newtkkt.f90"
                sources/feasgencan.f90 sources/algencan.f90)
    target_compile_definitions(algencan_cpunkjv_lib PRIVATE ALGENCAN_NEWTKKT ALGENCAN_JTJV ${TIMING_DEF})
    set_target_properties(algencan_cpunkjv_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/cpunkjv)
    target_include_directories(algencan_cpunkjv_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/cpunkjv
                               PRIVATE "${ALGENCAN_REF_DIR}/hsl/inc")
    target_link_libraries(algencan_cpunkjv_lib PUBLIC "${ALGENCAN_REF_DIR}/hsl/lib/libhsl.a" ${REF_BLAS_LIB})
    add_executable(algencan_cpunkjv cutest/algencanma.f90 ${DECODED_SRCS})
    target_include_directories(algencan_cpunkjv PRIVATE "${CUTEST_MOD_DIR}")
    set_target_properties(algencan_cpunkjv PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/cpunkjv_exe)
    target_link_libraries(algencan_cpunkjv PRIVATE algencan_cpunkjv_lib ${CUTEST_LIB})
    target_compile_definitions(algencan_cpunkjv PRIVATE ALGENCAN_JTJV ${TIMING_DEF})

    # Algencan-CG GPU com a aceleracao Newton-KKT do original (lss.f90 e
    # newtkkt.f90 do 4.0.0, MA57): igual a referencia exceto o subproblema (CG)
    if(GPU_ENABLED)
      add_library(algencan_gpunk_lib STATIC ${GENCAN_SRCS} ${GENCAN_DIR}/lssit_gpu.f90
                  ${GENCAN_DIR}/cgm_gpu.f90 sources/memev.f90
                  "${ALGENCAN_REF_DIR}/algencan/lss.f90" "${ALGENCAN_REF_DIR}/algencan/newtkkt.f90"
                  sources/feasgencan.f90 sources/algencan.f90)
      target_compile_definitions(algencan_gpunk_lib PRIVATE GENCAN_GPU ALGENCAN_NEWTKKT ${TIMING_DEF})
      set_target_properties(algencan_gpunk_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpunk)
      target_include_directories(algencan_gpunk_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/gpunk
                                 PRIVATE "${ALGENCAN_REF_DIR}/hsl/inc")
      target_link_libraries(algencan_gpunk_lib PUBLIC hsgen kernels hipfort_backend
                            "${ALGENCAN_REF_DIR}/hsl/lib/libhsl.a" ${REF_BLAS_LIB})
      add_executable(algencan_gpunk cutest/algencanma.f90 ${DECODED_SRCS})
      target_include_directories(algencan_gpunk PRIVATE "${CUTEST_MOD_DIR}")
      set_target_properties(algencan_gpunk PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpunk_exe)
      target_link_libraries(algencan_gpunk PRIVATE algencan_gpunk_lib ${CUTEST_LIB})
      target_compile_definitions(algencan_gpunk PRIVATE ${TIMING_DEF})
      message(STATUS "Algencan-CG: GPU com Newton-KKT ligada (algencan_gpunk)")

      # o mesmo, com J^T J sem montar (ALGENCAN_JTJV)
      add_library(algencan_gpunkjv_lib STATIC ${GENCAN_SRCS} ${GENCAN_DIR}/lssit_gpu.f90
                  ${GENCAN_DIR}/cgm_gpu.f90 sources/memev.f90
                  "${ALGENCAN_REF_DIR}/algencan/lss.f90" "${ALGENCAN_REF_DIR}/algencan/newtkkt.f90"
                  sources/feasgencan.f90 sources/algencan.f90)
      target_compile_definitions(algencan_gpunkjv_lib PRIVATE GENCAN_GPU ALGENCAN_NEWTKKT ALGENCAN_JTJV ${TIMING_DEF})
      set_target_properties(algencan_gpunkjv_lib PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpunkjv)
      target_include_directories(algencan_gpunkjv_lib PUBLIC ${CMAKE_BINARY_DIR}/mod/gpunkjv
                                 PRIVATE "${ALGENCAN_REF_DIR}/hsl/inc")
      target_link_libraries(algencan_gpunkjv_lib PUBLIC hsgen kernels hipfort_backend
                            "${ALGENCAN_REF_DIR}/hsl/lib/libhsl.a" ${REF_BLAS_LIB})
      add_executable(algencan_gpunkjv cutest/algencanma.f90 ${DECODED_SRCS})
      target_include_directories(algencan_gpunkjv PRIVATE "${CUTEST_MOD_DIR}")
      set_target_properties(algencan_gpunkjv PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/gpunkjv_exe)
      target_link_libraries(algencan_gpunkjv PRIVATE algencan_gpunkjv_lib ${CUTEST_LIB})
      target_compile_definitions(algencan_gpunkjv PRIVATE ALGENCAN_JTJV ${TIMING_DEF})
    endif()
  endif()
endif()

# ---- resumo -------------------------------------------------------------------
if(GPU_ENABLED)
  message(STATUS "Algencan-CG: GPU ligada (backend ${HIP_PLATFORM})")
else()
  message(STATUS "Algencan-CG: GPU desligada (GENCAN_GPU=${GENCAN_GPU}); so CPU")
endif()
if(GENCAN_TIMING)
  message(STATUS "Algencan-CG: contadores de medicao ligados; algencan_* escreve medicao.txt")
endif()
if(CUTEST_ENABLED)
  message(STATUS "Algencan-CG: CUTEst ligado (problema ${PROBLEM})")
else()
  list(JOIN _cutest_missing " " _msg)
  message(STATUS "Algencan-CG: CUTEst desligado (faltam ${_msg}); sem algencan_*")
endif()
