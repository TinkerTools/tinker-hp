cmake_minimum_required(VERSION 3.31)

option(TINKERHP_INTERNAL_VALIDATE_ONLY "Internal syntax-only configure path." OFF)
mark_as_advanced(TINKERHP_INTERNAL_VALIDATE_ONLY)

set(_tinkerhp_languages C CXX Fortran)
if(NOT TINKERHP_INTERNAL_VALIDATE_ONLY)
  list(APPEND _tinkerhp_languages CUDA)
endif()

project(TinkerHP VERSION 1.3.0 LANGUAGES ${_tinkerhp_languages})

foreach(_lang CXX Fortran CUDA)
  set(_release_flags "${CMAKE_${_lang}_FLAGS_RELEASE}")
  if(_release_flags)
    string(REGEX REPLACE "(^| )-O[0-9s]([ ]|$)" " " _release_flags "${_release_flags}")
    if(_lang STREQUAL "Fortran")
      string(REGEX REPLACE "(^| )-fast([ ]|$)" " " _release_flags "${_release_flags}")
    endif()
    string(STRIP "${_release_flags}" _release_flags)
    set(CMAKE_${_lang}_FLAGS_RELEASE "${_release_flags}" CACHE STRING "Release flags for ${_lang}" FORCE)
  endif()
endforeach()

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX "${CMAKE_SOURCE_DIR}" CACHE PATH "Install prefix" FORCE)
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_POSITION_INDEPENDENT_CODE OFF)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(GNUInstallDirs)
include(cmake/TinkerHPSourceLists.cmake)
include(cmake/TinkerHPPreflight.cmake)
include(cmake/TinkerHPBuildReport.cmake)
include(cmake/TinkerHPDeepHP.cmake)
include(cmake/TinkerHPColvars.cmake)
include(cmake/TinkerHPPlumed.cmake)

set(TINKERHP_BACKEND "GPU" CACHE STRING "Requested execution backend.")
set_property(CACHE TINKERHP_BACKEND PROPERTY STRINGS GPU CPU)

set(TINKERHP_PRECISION "DOUBLE" CACHE STRING "Floating-point precision mode.")
set_property(CACHE TINKERHP_PRECISION PROPERTY STRINGS DOUBLE MIXED SINGLE)

set(TINKERHP_LINK_MODE "STATIC" CACHE STRING "Internal Tinker-HP library link mode.")
set_property(CACHE TINKERHP_LINK_MODE PROPERTY STRINGS STATIC SHARED)

set(TINKERHP_FFT_BACKEND "GENERIC" CACHE STRING "2decomp FFT backend.")
set_property(CACHE TINKERHP_FFT_BACKEND PROPERTY STRINGS GENERIC FFTW3 MKL)

set(TINKERHP_GPU_ARCHITECTURES "native" CACHE STRING "NVIDIA GPU architectures: 'native', 'all', or a semicolon-separated SM list such as '70;80'.")
set_property(CACHE TINKERHP_GPU_ARCHITECTURES PROPERTY STRINGS native all)
set(TINKERHP_BINARY_SUFFIX "" CACHE STRING "Override executable suffix, including the leading dot.")
set(TINKERHP_INSTALL_BINDIR "${CMAKE_INSTALL_BINDIR}" CACHE STRING "Install destination for executables.")

option(TINKERHP_ENABLE_PLUMED "Enable Plumed integration." OFF)
option(TINKERHP_ENABLE_COLVARS "Enable Colvars integration." OFF)
option(TINKERHP_ENABLE_ORTHO_BOX_ONLY "Restrict the GPU build to orthogonal box shapes." OFF)
option(TINKERHP_ENABLE_FPA "Enable Fixed Precision Arithmetic in mixed precision." ON)
option(TINKERHP_ENABLE_NN "Enable neural-network plugin integration." OFF)
option(TINKERHP_ENABLE_NVTX "Enable NVTX markers." OFF)
option(TINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS
  "Register opt-in MPI scientific contracts." OFF)
option(TINKERHP_ENABLE_DC_SCIENTIFIC_TEST
  "Register the opt-in 200-step dc versus polar-alg 1 restart comparison (DOUBLE and MIXED+FPA)." OFF)
option(TINKERHP_ENABLE_PERFORMANCE_TESTS
  "Register opt-in performance observations for maintained scientific workloads." OFF)
option(TINKERHP_ENABLE_OPENMP "Enable OpenMP GPU offload mode." OFF)
option(TINKERHP_ENABLE_HIP "Enable HIP compilation path." OFF)
option(TINKERHP_ENABLE_NO_MUTATION "Enable no-mutation mode." OFF)
option(TINKERHP_ENABLE_NVSHMEM "Enable NVSHMEM support." OFF)

option(TINKERHP_ENABLE_NVIDIA_21X_WORKAROUND "Apply the NVHPC 21.3-21.9 workaround automatically." ON)
set(TINKERHP_NVIDIA_21X_WORKAROUND_FLAG "-Mnollvm" CACHE STRING "Compiler flag used for NVHPC 21.3-21.9.")
set(TINKERHP_NVFORTRAN_OPT_LEVEL "FAST" CACHE STRING
  "NVFORTRAN Fortran optimization level (FAST, O1, or O0).")
set_property(CACHE TINKERHP_NVFORTRAN_OPT_LEVEL PROPERTY STRINGS FAST O1 O0)
string(TOUPPER "${TINKERHP_NVFORTRAN_OPT_LEVEL}" TINKERHP_NVFORTRAN_OPT_LEVEL_NORMALIZED)
if(TINKERHP_NVFORTRAN_OPT_LEVEL_NORMALIZED STREQUAL "FAST")
  set(TINKERHP_NVFORTRAN_OPT_FLAG -fast)
elseif(TINKERHP_NVFORTRAN_OPT_LEVEL_NORMALIZED STREQUAL "O1")
  set(TINKERHP_NVFORTRAN_OPT_FLAG -O1)
elseif(TINKERHP_NVFORTRAN_OPT_LEVEL_NORMALIZED STREQUAL "O0")
  set(TINKERHP_NVFORTRAN_OPT_FLAG -O0)
else()
  message(FATAL_ERROR
    "TINKERHP_NVFORTRAN_OPT_LEVEL must be FAST, O1, or O0; got "
    "${TINKERHP_NVFORTRAN_OPT_LEVEL}")
endif()
option(TINKERHP_ENABLE_NVFORTRAN_NOINLINE
  "Disable NVFORTRAN inlining for all Fortran targets." OFF)

tinkerhp_validate_requested_configuration()
if(TINKERHP_LINK_MODE STREQUAL "SHARED")
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
else()
  set(CMAKE_POSITION_INDEPENDENT_CODE OFF)
endif()
tinkerhp_preflight_toolchain(TINKERHP_DETECTED_CUDA_VERSION TINKERHP_WORKAROUND_FLAGS)
tinkerhp_configure_deep_hp()

set(TINKERHP_GPU_ARCHITECTURES_REQUESTED "${TINKERHP_GPU_ARCHITECTURES}")
if(TINKERHP_GPU_ARCHITECTURES_REQUESTED STREQUAL "native")
  set(TINKERHP_GPU_ARCHITECTURES_REPORT "native")
  set(TINKERHP_CUDA_ARCHITECTURES_VALUE native)
  set(TINKERHP_NVIDIA_FORTRAN_ARCH_LIST ccnative)
elseif(TINKERHP_GPU_ARCHITECTURES_REQUESTED STREQUAL "all")
  set(TINKERHP_GPU_ARCHITECTURES_REPORT "all")
  set(TINKERHP_CUDA_ARCHITECTURES_VALUE all)
  set(TINKERHP_NVIDIA_FORTRAN_ARCH_LIST ccall)
else()
  set(TINKERHP_CUDA_ARCHITECTURES_VALUE "${TINKERHP_GPU_ARCHITECTURES}")
  set(TINKERHP_NVIDIA_FORTRAN_ARCHES "")
  foreach(_arch IN LISTS TINKERHP_GPU_ARCHITECTURES)
    if(NOT _arch MATCHES "^[0-9]+$")
      message(FATAL_ERROR
        "TINKERHP_GPU_ARCHITECTURES must be 'native', 'all', or a semicolon-separated list of numeric SM values; got '${_arch}'."
      )
    endif()
    list(APPEND TINKERHP_NVIDIA_FORTRAN_ARCHES "cc${_arch}")
  endforeach()
  if(NOT TINKERHP_NVIDIA_FORTRAN_ARCHES)
    message(FATAL_ERROR
      "TINKERHP_GPU_ARCHITECTURES must not be empty; use 'native', 'all', or a semicolon-separated SM list."
    )
  endif()
  list(JOIN TINKERHP_GPU_ARCHITECTURES "," TINKERHP_GPU_ARCHITECTURES_REPORT)
  list(JOIN TINKERHP_NVIDIA_FORTRAN_ARCHES "," TINKERHP_NVIDIA_FORTRAN_ARCH_LIST)
endif()

if(TINKERHP_ENABLE_PLUMED AND TINKERHP_ENABLE_COLVARS)
  message(WARNING
    "TINKERHP_ENABLE_PLUMED and TINKERHP_ENABLE_COLVARS are both ON. "
    "This uncommon combined configuration is supported but has no dedicated preset and is not validated."
  )
endif()

if(TINKERHP_BINARY_SUFFIX STREQUAL "")
  set(TINKERHP_EFFECTIVE_BINARY_SUFFIX "")
  if(TINKERHP_ENABLE_NN)
    string(APPEND TINKERHP_EFFECTIVE_BINARY_SUFFIX "_nn")
  endif()
  if(TINKERHP_ENABLE_PLUMED)
    string(APPEND TINKERHP_EFFECTIVE_BINARY_SUFFIX "_plm")
  endif()
  if(TINKERHP_ENABLE_COLVARS)
    string(APPEND TINKERHP_EFFECTIVE_BINARY_SUFFIX "_clv")
  endif()
  if(TINKERHP_PRECISION STREQUAL "MIXED")
    if(TINKERHP_ENABLE_FPA)
      string(APPEND TINKERHP_EFFECTIVE_BINARY_SUFFIX ".fpa")
    else()
      string(APPEND TINKERHP_EFFECTIVE_BINARY_SUFFIX ".mixed")
    endif()
  else()
    string(APPEND TINKERHP_EFFECTIVE_BINARY_SUFFIX ".gpu")
  endif()
else()
  set(TINKERHP_EFFECTIVE_BINARY_SUFFIX "${TINKERHP_BINARY_SUFFIX}")
endif()

set(TINKERHP_MODULE_DIR "${CMAKE_BINARY_DIR}/mod")
set(TINKERHP_MAIN_MODULE_DIR "${TINKERHP_MODULE_DIR}/tinkerhp")
set(TINKERHP_WRAPPER_MODULE_DIR "${TINKERHP_MODULE_DIR}/wrappers")
set(TINKERHP_2DECOMP_MODULE_DIR "${TINKERHP_MODULE_DIR}/2decomp_fft")

set(TINKERHP_NVIDIA_GPU_FLAG
  "-gpu=${TINKERHP_NVIDIA_FORTRAN_ARCH_LIST},cuda${TINKERHP_DETECTED_CUDA_VERSION},unroll"
)
if(TINKERHP_NVFORTRAN_OPT_LEVEL_NORMALIZED STREQUAL "O0")
  # NVHPC 24.7 emits invalid NVVM debug metadata for O0 OpenACC code.
  string(APPEND TINKERHP_NVIDIA_GPU_FLAG ",nodebug")
endif()

if(TINKERHP_PRECISION STREQUAL "MIXED")
  string(APPEND TINKERHP_NVIDIA_GPU_FLAG ",fastmath")
  set(TINKERHP_FORTRAN_REAL_FLAG -r4)
  set(TINKERHP_MIXED_CUDA_FLAGS --use_fast_math)
else()
  set(TINKERHP_FORTRAN_REAL_FLAG -r8)
  set(TINKERHP_MIXED_CUDA_FLAGS)
endif()

set(TINKERHP_COMMON_FORTRAN_FLAGS
  -traceback
  -g
  ${TINKERHP_NVFORTRAN_OPT_FLAG}
  -Mdalign
  ${TINKERHP_FORTRAN_REAL_FLAG}
  -acc
  "${TINKERHP_NVIDIA_GPU_FLAG}"
  ${TINKERHP_WORKAROUND_FLAGS}
)

set(TINKERHP_GPU_INLINING_FLAGS)
if(NOT TINKERHP_ENABLE_NVFORTRAN_NOINLINE)
  list(APPEND TINKERHP_GPU_INLINING_FLAGS -Minline=maxsize:340)
endif()
set(TINKERHP_GPU_FORTRAN_EXTRA_FLAGS
  -cuda
  ${TINKERHP_GPU_INLINING_FLAGS}
)

set(TINKERHP_CUDA_FORTRAN_FLAGS
  -traceback
  -g
  ${TINKERHP_NVFORTRAN_OPT_FLAG}
  -Mdalign
  ${TINKERHP_FORTRAN_REAL_FLAG}
  -cuda
  "${TINKERHP_NVIDIA_GPU_FLAG}"
  ${TINKERHP_GPU_INLINING_FLAGS}
  ${TINKERHP_WORKAROUND_FLAGS}
)

set(TINKERHP_HOST_CXX_FLAGS
  -traceback
  -g
  -fast
  -Mdalign
  -std=c++14
  ${TINKERHP_WORKAROUND_FLAGS}
)

set(TINKERHP_CXX_FLAGS
  ${TINKERHP_HOST_CXX_FLAGS}
  -acc
  "${TINKERHP_NVIDIA_GPU_FLAG}"
  # include paths of the NVHPC math libraries (cusolverDn.h, cublas_v2.h)
  -cudalib=cusolver,cublas
)

set(TINKERHP_CUDA_FLAGS
  -std=c++14
  -g
  -O3
  -ccbin
  "${CMAKE_CXX_COMPILER}"
  ${TINKERHP_MIXED_CUDA_FLAGS}
)

set(TINKERHP_GPU_LINK_OPTIONS
  -acc
  "${TINKERHP_NVIDIA_GPU_FLAG}"
  -cuda
  -cudalib=curand,cufft,cublas
  -lcusolver
)

# NVHPC 24.7 can ICE when CMake's Unix Makefiles generator passes an absolute
# Fortran source path.  The compiler launcher keeps the generated graph intact
# while making project Fortran source paths relative to the build directory.
# It also removes the redundant _OPENACC definition from NVHPC invocations:
# -acc already provides it, whereas CMake still retains the definition for its
# Makefile conditional-module dependency scan.
if(CMAKE_GENERATOR STREQUAL "Unix Makefiles"
    AND CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
  set(TINKERHP_MAKEFILE_LAUNCHER_SOURCE_DIR "${CMAKE_SOURCE_DIR}")
  set(TINKERHP_NVHPC_MAKEFILE_FORTRAN_LAUNCHER
    "${CMAKE_BINARY_DIR}/cmake/tinkerhp-nvhpc-make-fortran-launcher.sh")
  file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/cmake")
  configure_file(
    "${CMAKE_SOURCE_DIR}/cmake/TinkerHPNVHPCMakeFortranLauncher.sh.in"
    "${TINKERHP_NVHPC_MAKEFILE_FORTRAN_LAUNCHER}"
    @ONLY
  )
  file(CHMOD "${TINKERHP_NVHPC_MAKEFILE_FORTRAN_LAUNCHER}"
    PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE
  )
  set(CMAKE_Fortran_COMPILER_LAUNCHER "${TINKERHP_NVHPC_MAKEFILE_FORTRAN_LAUNCHER}")
endif()

# Fortran_PREPROCESS generates an intermediate used by CMake's module-dependency
# scanner.  Keep macro definitions in COMPILE_DEFINITIONS: CMake supplies them
# to that preprocessing step, but does not pass them to compilation of the
# already-preprocessed intermediate.
function(tinkerhp_add_preprocessor_definitions target_name)
  get_target_property(_target_type ${target_name} TYPE)
  if(_target_type STREQUAL "INTERFACE_LIBRARY")
    set(_definition_scope INTERFACE)
  else()
    set(_definition_scope PRIVATE)
  endif()
  if(NOT "${ARGN}" STREQUAL "")
    target_compile_definitions(${target_name} ${_definition_scope} ${ARGN})
  endif()
endfunction()

set(TINKERHP_MAIN_PREPROCESS_DEFINITIONS)
if(TINKERHP_PRECISION STREQUAL "MIXED")
  list(APPEND TINKERHP_MAIN_PREPROCESS_DEFINITIONS MIXED)
  if(TINKERHP_ENABLE_FPA)
    list(APPEND TINKERHP_MAIN_PREPROCESS_DEFINITIONS USE_DETERMINISTIC_REDUCTION)
  endif()
endif()
if(TINKERHP_ENABLE_ORTHO_BOX_ONLY)
  list(APPEND TINKERHP_MAIN_PREPROCESS_DEFINITIONS ORTHOGONAL_BOX_SHAPE_ONLY)
endif()
if(TINKERHP_ENABLE_NVTX)
  list(APPEND TINKERHP_MAIN_PREPROCESS_DEFINITIONS USE_NVTX)
endif()
if(TINKERHP_ENABLE_NO_MUTATION)
  list(APPEND TINKERHP_MAIN_PREPROCESS_DEFINITIONS TINKER_NO_MUTATE)
endif()
if(TINKERHP_ENABLE_NN)
  list(APPEND TINKERHP_MAIN_PREPROCESS_DEFINITIONS NN_SUPPORT)
endif()

set(TINKERHP_CUDA_PREPROCESS_DEFINITIONS)
if(TINKERHP_PRECISION STREQUAL "MIXED")
  list(APPEND TINKERHP_CUDA_PREPROCESS_DEFINITIONS USE_ERFC_HASTINGS)
endif()

# NVHPC defines these macros while compiling with -acc and -cuda.  The Unix
# Makefiles dependency scanner does not infer them from compile options, so
# pass them explicitly there to retain the conditional module graph.  Apply
# _CUDA to every Fortran target configured with -cuda. Ninja receives NVHPC's
# preprocessed scan input and must not receive redefinitions.
set(TINKERHP_OPENACC_PREPROCESS_DEFINITIONS)
set(TINKERHP_CUDA_FORTRAN_PREPROCESS_DEFINITIONS)
if(CMAKE_GENERATOR STREQUAL "Unix Makefiles")
  list(APPEND TINKERHP_OPENACC_PREPROCESS_DEFINITIONS _OPENACC)
  list(APPEND TINKERHP_CUDA_FORTRAN_PREPROCESS_DEFINITIONS _CUDA)
endif()

if(TINKERHP_PRECISION STREQUAL "DOUBLE")
  set(TINKERHP_2DECOMP_PREPROCESS_DEFINITIONS DOUBLE_PREC OVERWRITE)
else()
  set(TINKERHP_2DECOMP_PREPROCESS_DEFINITIONS OVERWRITE)
endif()

set(TINKERHP_PLUMED_PREPROCESS_DEFINITIONS)
if(TINKERHP_ENABLE_PLUMED)
  list(APPEND TINKERHP_PLUMED_PREPROCESS_DEFINITIONS PLUMED)
endif()

set(TINKERHP_COLVARS_PREPROCESS_DEFINITIONS)
if(TINKERHP_ENABLE_COLVARS)
  list(APPEND TINKERHP_COLVARS_PREPROCESS_DEFINITIONS COLVARS COLVARS_MPI COLVARS_TCL)
endif()

if(NOT TINKERHP_INTERNAL_VALIDATE_ONLY)
  set(CMAKE_CUDA_ARCHITECTURES "${TINKERHP_CUDA_ARCHITECTURES_VALUE}")
  set(CMAKE_CUDA_RUNTIME_LIBRARY None)
endif()

tinkerhp_configure_plumed()
tinkerhp_configure_colvars(${TINKERHP_HOST_CXX_FLAGS})
tinkerhp_add_deep_hp_plugin()

find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)

set(TINKERHP_BLAS_LINK_LIBRARIES
  -lblas_lp64
)
set(TINKERHP_LAPACK_LINK_LIBRARIES
  -llapack_lp64
)
set(TINKERHP_NVTX_LINK_LIBRARIES)
if(TINKERHP_ENABLE_NVTX)
  list(APPEND TINKERHP_NVTX_LINK_LIBRARIES -lnvToolsExt)
endif()

if(TINKERHP_INTERNAL_VALIDATE_ONLY)
  add_library(tinkerhp_wrapper INTERFACE)
  target_include_directories(tinkerhp_wrapper INTERFACE wrappers)
else()
  add_subdirectory(wrappers)
endif()

add_subdirectory(2decomp_fft)

tinkerhp_partition_fortran_sources(TINKERHP_FORTRAN_COMMON_SRCS TINKERHP_FORTRAN_GPU_SRCS)

# CMake preprocesses each source to discover Fortran module dependencies.  The
# compiler must consume that generated *.f90-pp.f90 file as Fortran, without a
# second -cpp pass (NVFORTRAN otherwise crashes on its CPP line markers).
# Compile submodules after their base and CUDA Fortran module providers.
set(TINKERHP_SUBMODULE_SRCS)
foreach(_source IN LISTS MOD_SRCS)
  if(_source MATCHES "/sm_.*\\.f90$")
    list(APPEND TINKERHP_SUBMODULE_SRCS "${_source}")
  endif()
endforeach()
list(REMOVE_ITEM MOD_SRCS ${TINKERHP_SUBMODULE_SRCS})
list(APPEND TINKERHP_FORTRAN_GPU_SRCS ${TINKERHP_SUBMODULE_SRCS})

if(TINKERHP_ENABLE_NVFORTRAN_NOINLINE)
  set(_tinkerhp_nvhpc_noinline_sources
    ${MOD_SRCS}
    ${TINKERHP_FORTRAN_COMMON_SRCS}
    ${TINKERHP_FORTRAN_GPU_SRCS}
    ${DEV_F_SRCS}
  )
  list(REMOVE_DUPLICATES _tinkerhp_nvhpc_noinline_sources)
  set_property(SOURCE ${_tinkerhp_nvhpc_noinline_sources}
    APPEND PROPERTY COMPILE_OPTIONS "-Mnoinline"
  )
endif()

set(TINKERHP_DIRECT_FORTRAN_PREPROCESS_SRCS
  ${MOD_SRCS}
  ${TINKERHP_FORTRAN_COMMON_SRCS}
  ${TINKERHP_FORTRAN_GPU_SRCS}
  ${DEV_F_SRCS}
)
foreach(_program IN LISTS TINKERHP_PROGRAM_TARGETS)
  list(APPEND TINKERHP_DIRECT_FORTRAN_PREPROCESS_SRCS "source/${_program}.f90")
endforeach()
list(REMOVE_DUPLICATES TINKERHP_DIRECT_FORTRAN_PREPROCESS_SRCS)
set_source_files_properties(${TINKERHP_DIRECT_FORTRAN_PREPROCESS_SRCS} PROPERTIES
  Fortran_PREPROCESS ON
)

function(tinkerhp_configure_fortran_target target_name module_dir extra_flags)
  set_target_properties(${target_name} PROPERTIES
    Fortran_MODULE_DIRECTORY "${module_dir}"
    LINKER_LANGUAGE Fortran
  )
  target_compile_options(${target_name} PRIVATE
    $<$<COMPILE_LANGUAGE:Fortran>:${TINKERHP_COMMON_FORTRAN_FLAGS};${extra_flags}>
  )
  target_include_directories(${target_name} PRIVATE
    "${TINKERHP_WRAPPER_MODULE_DIR}"
    "${CMAKE_SOURCE_DIR}/source"
    "${TINKERHP_MAIN_MODULE_DIR}"
    "${TINKERHP_2DECOMP_MODULE_DIR}"
  )
  get_target_property(_tinkerhp_target_type ${target_name} TYPE)
  if(TINKERHP_LINK_MODE STREQUAL "SHARED" AND _tinkerhp_target_type STREQUAL "EXECUTABLE")
    # an executable takes 2DECOMP from the shared core, see tinkerhp_core
    target_link_libraries(${target_name} PRIVATE
      $<COMPILE_ONLY:tinkerhp_2decomp_fft>
      tinkerhp_wrapper
    )
  else()
    target_link_libraries(${target_name} PRIVATE
      tinkerhp_2decomp_fft
      tinkerhp_wrapper
    )
  endif()
  target_link_options(${target_name} PRIVATE ${TINKERHP_GPU_LINK_OPTIONS})
endfunction()

add_library(tinkerhp_modules OBJECT ${MOD_SRCS})
tinkerhp_configure_fortran_target(tinkerhp_modules "${TINKERHP_MAIN_MODULE_DIR}" "${TINKERHP_GPU_FORTRAN_EXTRA_FLAGS}")
add_dependencies(tinkerhp_modules tinkerhp_wrapper tinkerhp_2decomp_fft)

add_library(tinkerhp_fortran_common OBJECT ${TINKERHP_FORTRAN_COMMON_SRCS})
tinkerhp_configure_fortran_target(tinkerhp_fortran_common "${TINKERHP_MAIN_MODULE_DIR}" "")
add_dependencies(tinkerhp_fortran_common tinkerhp_wrapper)

add_library(tinkerhp_fortran_gpu OBJECT ${TINKERHP_FORTRAN_GPU_SRCS})
tinkerhp_configure_fortran_target(tinkerhp_fortran_gpu "${TINKERHP_MAIN_MODULE_DIR}" "${TINKERHP_GPU_FORTRAN_EXTRA_FLAGS}")
add_dependencies(tinkerhp_fortran_gpu tinkerhp_wrapper)

add_library(tinkerhp_cuda_fortran OBJECT ${DEV_F_SRCS})
set_target_properties(tinkerhp_cuda_fortran PROPERTIES
  Fortran_MODULE_DIRECTORY "${TINKERHP_MAIN_MODULE_DIR}"
)
target_compile_options(tinkerhp_cuda_fortran PRIVATE
  $<$<COMPILE_LANGUAGE:Fortran>:${TINKERHP_CUDA_FORTRAN_FLAGS}>
)
target_include_directories(tinkerhp_cuda_fortran PRIVATE
  "${TINKERHP_WRAPPER_MODULE_DIR}"
  "${CMAKE_SOURCE_DIR}/source"
  "${TINKERHP_MAIN_MODULE_DIR}"
)
add_dependencies(tinkerhp_cuda_fortran tinkerhp_wrapper)
target_link_libraries(tinkerhp_cuda_fortran PRIVATE
  tinkerhp_modules
  tinkerhp_2decomp_fft
  tinkerhp_wrapper
)
set_source_files_properties(${DEV_F_SRCS} PROPERTIES LANGUAGE Fortran)
set_source_files_properties(
  source/promoamd.f90
  source/promosmd.f90
  PROPERTIES COMPILE_OPTIONS "-Mbackslash"
)

target_link_libraries(tinkerhp_fortran_common PRIVATE
  tinkerhp_modules
  tinkerhp_cuda_fortran
)
target_link_libraries(tinkerhp_fortran_gpu PRIVATE
  tinkerhp_modules
  tinkerhp_cuda_fortran
)

if(TINKERHP_ENABLE_COLVARS)
  list(APPEND CC_SRCS source/colvarproxy_tinkerhp.cpp)
  # the proxy includes the Colvars headers, which need C++17
  set_source_files_properties(source/colvarproxy_tinkerhp.cpp PROPERTIES
    COMPILE_OPTIONS "-std=c++17"
    COMPILE_DEFINITIONS "OMPI_SKIP_MPICXX;MPICH_SKIP_MPICXX"
  )
endif()

add_library(tinkerhp_cxx OBJECT ${CC_SRCS})
target_compile_options(tinkerhp_cxx PRIVATE
  $<$<COMPILE_LANGUAGE:CXX>:${TINKERHP_CXX_FLAGS}>
)
target_include_directories(tinkerhp_cxx PRIVATE
  "${CMAKE_SOURCE_DIR}/source"
)
if(TINKERHP_ENABLE_COLVARS)
  target_include_directories(tinkerhp_cxx PRIVATE
    "${COLVARS_HOME}/src"
    "${TINKERHP_COLVARS_TCL_INCLUDE_DIR}"
  )
endif()

if(NOT TINKERHP_INTERNAL_VALIDATE_ONLY)
  add_library(tinkerhp_cuda OBJECT ${DEV_CC_SRCS})
  set_target_properties(tinkerhp_cuda PROPERTIES
    CUDA_ARCHITECTURES "${TINKERHP_CUDA_ARCHITECTURES_VALUE}"
  )
  target_compile_options(tinkerhp_cuda PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:${TINKERHP_CUDA_FLAGS}>
  )
  target_include_directories(tinkerhp_cuda PRIVATE
    "${CMAKE_SOURCE_DIR}/source"
  )
endif()

set(TINKERHP_COMMON_COMPILE_TARGETS
  tinkerhp_modules
  tinkerhp_fortran_common
  tinkerhp_fortran_gpu
  tinkerhp_cuda_fortran
  tinkerhp_cxx
)
if(TARGET tinkerhp_cuda)
  list(APPEND TINKERHP_COMMON_COMPILE_TARGETS tinkerhp_cuda)
endif()

function(tinkerhp_apply_main_preprocessor_definitions target_name)
  tinkerhp_add_preprocessor_definitions(${target_name}
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
  )
endfunction()

foreach(_target IN LISTS TINKERHP_COMMON_COMPILE_TARGETS)
  tinkerhp_apply_main_preprocessor_definitions(${_target})
endforeach()
foreach(_target
    tinkerhp_2decomp_fft
    tinkerhp_modules
    tinkerhp_fortran_common
    tinkerhp_fortran_gpu)
  tinkerhp_add_preprocessor_definitions(${_target}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
endforeach()
foreach(_target
    tinkerhp_fortran_gpu
    tinkerhp_cuda_fortran)
  tinkerhp_add_preprocessor_definitions(${_target}
    ${TINKERHP_CUDA_FORTRAN_PREPROCESS_DEFINITIONS}
  )
endforeach()
if(TINKERHP_PRECISION STREQUAL "MIXED" AND TARGET tinkerhp_cuda)
  tinkerhp_add_preprocessor_definitions(tinkerhp_cuda
    ${TINKERHP_CUDA_PREPROCESS_DEFINITIONS}
  )
endif()

if(TINKERHP_ENABLE_PLUMED)
  set(_tinkerhp_plumed_compile_targets
    tinkerhp_modules
    tinkerhp_fortran_common
    tinkerhp_fortran_gpu
    tinkerhp_cuda_fortran
  )
  if(TARGET tinkerhp_cuda)
    list(APPEND _tinkerhp_plumed_compile_targets tinkerhp_cuda)
  endif()
  foreach(_target IN LISTS _tinkerhp_plumed_compile_targets)
    tinkerhp_add_preprocessor_definitions(${_target}
      ${TINKERHP_PLUMED_PREPROCESS_DEFINITIONS}
    )
  endforeach()
endif()

if(TINKERHP_ENABLE_COLVARS)
  set(_tinkerhp_colvars_compile_targets
    tinkerhp_modules
    tinkerhp_fortran_common
    tinkerhp_fortran_gpu
    tinkerhp_cuda_fortran
    tinkerhp_cxx
  )
  if(NOT TINKERHP_INTERNAL_VALIDATE_ONLY)
    list(APPEND _tinkerhp_colvars_compile_targets tinkerhp_cuda)
  endif()
  foreach(_target IN LISTS _tinkerhp_colvars_compile_targets)
    tinkerhp_add_preprocessor_definitions(${_target}
      ${TINKERHP_COLVARS_PREPROCESS_DEFINITIONS}
    )
  endforeach()
endif()

add_library(tinkerhp_core ${TINKERHP_LINK_MODE}
  $<TARGET_OBJECTS:tinkerhp_modules>
  $<TARGET_OBJECTS:tinkerhp_fortran_common>
  $<TARGET_OBJECTS:tinkerhp_fortran_gpu>
  $<TARGET_OBJECTS:tinkerhp_cuda_fortran>
  $<TARGET_OBJECTS:tinkerhp_cxx>
)

if(NOT TINKERHP_INTERNAL_VALIDATE_ONLY)
  target_sources(tinkerhp_core PRIVATE $<TARGET_OBJECTS:tinkerhp_cuda>)
endif()

# the shared core holds 2DECOMP and exports it; a second copy in an
# executable would split the decomp_2d module state in two
if(TINKERHP_LINK_MODE STREQUAL "SHARED")
  target_link_libraries(tinkerhp_core
    PRIVATE tinkerhp_2decomp_fft
    INTERFACE $<COMPILE_ONLY:tinkerhp_2decomp_fft>
  )
else()
  target_link_libraries(tinkerhp_core PUBLIC tinkerhp_2decomp_fft)
endif()
target_link_libraries(tinkerhp_core PUBLIC
  tinkerhp_wrapper
  ${TINKERHP_BLAS_LINK_LIBRARIES}
  ${TINKERHP_LAPACK_LINK_LIBRARIES}
  ${TINKERHP_NVTX_LINK_LIBRARIES}
)

if(TINKERHP_LINK_MODE STREQUAL "SHARED")
  set_target_properties(tinkerhp_core PROPERTIES
    LINKER_LANGUAGE Fortran
    BUILD_WITH_INSTALL_RPATH TRUE
  )
  target_link_options(tinkerhp_core PRIVATE ${TINKERHP_GPU_LINK_OPTIONS})
endif()

if(TINKERHP_LINK_MODE STREQUAL "SHARED")
  # The shared core carries the C interface (include/tinkerhp.h); the
  # Python package loads the GPU platform as libtinkerhp_gpu.so.
  set(_tinkerhp_capi_link "libtinkerhp_gpu${CMAKE_SHARED_LIBRARY_SUFFIX}")
  add_custom_command(TARGET tinkerhp_core POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E create_symlink
      $<TARGET_FILE_NAME:tinkerhp_core> "${CMAKE_BINARY_DIR}/lib/${_tinkerhp_capi_link}"
    VERBATIM
  )
  install(FILES "${CMAKE_SOURCE_DIR}/include/tinkerhp.h"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
endif()

if(TINKERHP_ENABLE_NN)
  target_link_libraries(tinkerhp_core PUBLIC tinkerhp_mlinterface)
endif()

if(TINKERHP_ENABLE_COLVARS)
  add_dependencies(tinkerhp_core tinkerhp_colvars)
  target_link_libraries(tinkerhp_core PUBLIC tinkerhp_colvars_link)
endif()

if(TINKERHP_ENABLE_PLUMED)
  add_dependencies(tinkerhp_core tinkerhp_plumed)
  target_link_libraries(tinkerhp_core PUBLIC tinkerhp_plumed_link)
endif()

target_include_directories(tinkerhp_core PUBLIC
  "${CMAKE_SOURCE_DIR}/source"
  "${TINKERHP_MAIN_MODULE_DIR}"
)

set_target_properties(tinkerhp_core PROPERTIES
  ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib"
  LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib"
)

set(_tinkerhp_runtime_rpaths)
if(TINKERHP_LINK_MODE STREQUAL "SHARED" OR TINKERHP_ENABLE_NN)
  if(APPLE)
    set(_tinkerhp_runtime_library_rpath "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
  else()
    set(_tinkerhp_runtime_library_rpath "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
  endif()
  list(APPEND _tinkerhp_runtime_rpaths "${_tinkerhp_runtime_library_rpath}")
  if(TINKERHP_ENABLE_NN)
    list(APPEND _tinkerhp_runtime_rpaths "${TINKERHP_DEEPHP_PYTHON_LIBRARY_DIR}")
  endif()
  # the install RPATH replaces the build one, which held the PLUMED libraries
  if(TINKERHP_ENABLE_PLUMED)
    list(APPEND _tinkerhp_runtime_rpaths "${PLUMED_HOME}/lib")
  endif()
endif()

if(TINKERHP_LINK_MODE STREQUAL "SHARED")
  # Loaded by another program (the Python package), the shared core finds
  # the Deep-HP plugin and libpython itself; the programs of the build tree
  # find the core in lib/ when the install directory is another one (lib64)
  if(APPLE)
    set(_tinkerhp_core_origin "@loader_path")
  else()
    set(_tinkerhp_core_origin "$ORIGIN")
  endif()
  set_target_properties(tinkerhp_core PROPERTIES
    INSTALL_RPATH "${_tinkerhp_core_origin};${_tinkerhp_runtime_rpaths}"
  )
  if(NOT CMAKE_INSTALL_LIBDIR STREQUAL "lib")
    list(APPEND _tinkerhp_runtime_rpaths "${_tinkerhp_core_origin}/../lib")
  endif()
endif()

# An executable linked against the shared core must keep its MPI sentinels
# local: the ones of the core must be the ones libmpi_mpifh sees
function(tinkerhp_keep_mpi_sentinels_local target_name)
  if(TINKERHP_LINK_MODE STREQUAL "SHARED" AND NOT APPLE)
    set(_tinkerhp_program_symbols "${CMAKE_SOURCE_DIR}/cmake/TinkerHPProgramSymbols.map")
    target_link_options(${target_name} PRIVATE
      "LINKER:--version-script=${_tinkerhp_program_symbols}"
    )
    set_property(TARGET ${target_name} APPEND PROPERTY LINK_DEPENDS
      "${_tinkerhp_program_symbols}"
    )
  endif()
endfunction()

foreach(_program IN LISTS TINKERHP_PROGRAM_TARGETS)
  add_executable(${_program} "source/${_program}.f90")
  tinkerhp_apply_main_preprocessor_definitions(${_program})
  set_target_properties(${_program} PROPERTIES
    Fortran_MODULE_DIRECTORY "${TINKERHP_MAIN_MODULE_DIR}"
    LINKER_LANGUAGE Fortran
    OUTPUT_NAME "${_program}${TINKERHP_EFFECTIVE_BINARY_SUFFIX}"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
  )
  set(_tinkerhp_program_fortran_flags ${TINKERHP_COMMON_FORTRAN_FLAGS})
  if(TINKERHP_LINK_MODE STREQUAL "SHARED" AND _program STREQUAL "radial")
    # radial is a serial analysis utility.  Its OpenACC compilation creates
    # device references to module data that NVHPC cannot resolve from a shared
    # core, so keep this utility host-only in shared-core builds.
    list(REMOVE_ITEM _tinkerhp_program_fortran_flags
      -acc
      "${TINKERHP_NVIDIA_GPU_FLAG}"
    )
  else()
    tinkerhp_add_preprocessor_definitions(${_program}
      ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
    )
  endif()
  target_compile_options(${_program} PRIVATE
    $<$<COMPILE_LANGUAGE:Fortran>:${_tinkerhp_program_fortran_flags}>
  )
  target_link_options(${_program} PRIVATE ${TINKERHP_GPU_LINK_OPTIONS})
  tinkerhp_keep_mpi_sentinels_local(${_program})
  target_include_directories(${_program} PRIVATE
    "${CMAKE_SOURCE_DIR}/source"
  )
  add_dependencies(${_program}
    tinkerhp_modules
    tinkerhp_cuda_fortran
  )
  target_link_libraries(${_program} PRIVATE
    tinkerhp_core
    ${TINKERHP_BLAS_LINK_LIBRARIES}
    ${TINKERHP_LAPACK_LINK_LIBRARIES}
  )
  if(TINKERHP_ENABLE_NN)
    add_dependencies(${_program} tinkerhp_mlinterface_build)
  endif()
  if(TINKERHP_LINK_MODE STREQUAL "SHARED" OR TINKERHP_ENABLE_NN)
    set_target_properties(${_program} PROPERTIES
      BUILD_RPATH "${_tinkerhp_runtime_rpaths}"
      INSTALL_RPATH "${_tinkerhp_runtime_rpaths}"
      BUILD_WITH_INSTALL_RPATH TRUE
    )
  endif()
  install(TARGETS ${_program} RUNTIME DESTINATION "${TINKERHP_INSTALL_BINDIR}")
endforeach()

if(TINKERHP_INTERNAL_VALIDATE_ONLY AND TINKERHP_ENABLE_NN)
  set(_tinkerhp_runtime_rpath_probe_source
    "${CMAKE_CURRENT_BINARY_DIR}/tinkerhp_deephp_runtime_rpath_probe.c")
  file(WRITE "${_tinkerhp_runtime_rpath_probe_source}" "int main(void) { return 0; }\n")
  add_executable(tinkerhp-deephp-runtime-rpath-probe EXCLUDE_FROM_ALL
    "${_tinkerhp_runtime_rpath_probe_source}")
  set_target_properties(tinkerhp-deephp-runtime-rpath-probe PROPERTIES
    BUILD_RPATH "${_tinkerhp_runtime_rpaths}"
    INSTALL_RPATH "${_tinkerhp_runtime_rpaths}"
    BUILD_WITH_INSTALL_RPATH TRUE
  )
  install(TARGETS tinkerhp-deephp-runtime-rpath-probe
    RUNTIME DESTINATION "${TINKERHP_INSTALL_BINDIR}"
    COMPONENT tinkerhp-deephp-runtime-rpath-contract
  )
endif()

install(TARGETS tinkerhp_core tinkerhp_2decomp_fft
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
)

if(TINKERHP_LINK_MODE STREQUAL "SHARED")
  # the link of the build tree, installed as a link after the core (the
  # install directory exists then; --prefix and DESTDIR apply)
  install(FILES "${CMAKE_BINARY_DIR}/lib/${_tinkerhp_capi_link}"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}")
endif()

if(TINKERHP_ENABLE_NN)
  install(FILES "${TINKERHP_DEEPHP_PLUGIN}" DESTINATION "${CMAKE_INSTALL_LIBDIR}")
endif()

if(NOT TINKERHP_INTERNAL_VALIDATE_ONLY)
  install(TARGETS tinkerhp_wrapper
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  )
endif()

tinkerhp_generate_build_report(
  OUTPUT "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
  CMAKE_BUILD_TYPE "${CMAKE_BUILD_TYPE}"
  CMAKE_C_COMPILER "${CMAKE_C_COMPILER}"
  CMAKE_CXX_COMPILER "${CMAKE_CXX_COMPILER}"
  CMAKE_Fortran_COMPILER "${CMAKE_Fortran_COMPILER}"
  CMAKE_CUDA_COMPILER "${CMAKE_CUDA_COMPILER}"
  CMAKE_CXX_COMPILER_ID "${CMAKE_CXX_COMPILER_ID}"
  CMAKE_CXX_COMPILER_VERSION "${CMAKE_CXX_COMPILER_VERSION}"
  CMAKE_Fortran_COMPILER_ID "${CMAKE_Fortran_COMPILER_ID}"
  CMAKE_Fortran_COMPILER_VERSION "${CMAKE_Fortran_COMPILER_VERSION}"
  CMAKE_CUDA_COMPILER_ID "${CMAKE_CUDA_COMPILER_ID}"
  CMAKE_CUDA_COMPILER_VERSION "${CMAKE_CUDA_COMPILER_VERSION}"
  TINKERHP_BACKEND "${TINKERHP_BACKEND}"
  TINKERHP_PRECISION "${TINKERHP_PRECISION}"
  TINKERHP_LINK_MODE "${TINKERHP_LINK_MODE}"
  TINKERHP_NVFORTRAN_OPT_LEVEL "${TINKERHP_NVFORTRAN_OPT_LEVEL_NORMALIZED}"
  TINKERHP_ENABLE_ORTHO_BOX_ONLY "${TINKERHP_ENABLE_ORTHO_BOX_ONLY}"
  TINKERHP_ENABLE_FPA "${TINKERHP_ENABLE_FPA}"
  TINKERHP_ENABLE_NVFORTRAN_NOINLINE "${TINKERHP_ENABLE_NVFORTRAN_NOINLINE}"
  TINKERHP_ENABLE_NVTX "${TINKERHP_ENABLE_NVTX}"
  TINKERHP_ENABLE_NO_MUTATION "${TINKERHP_ENABLE_NO_MUTATION}"
  TINKERHP_ENABLE_NN "${TINKERHP_ENABLE_NN}"
  TINKERHP_DEEPHP_ENVIRONMENT_ORIGIN "${TINKERHP_DEEPHP_ENVIRONMENT_ORIGIN}"
  TINKERHP_DEEPHP_PYTHON "${TINKERHP_DEEPHP_PYTHON}"
  TINKERHP_DEEPHP_PYTHON_VERSION "${TINKERHP_DEEPHP_PYTHON_VERSION}"
  TINKERHP_DEEPHP_PYTHON_LIBRARY "${TINKERHP_DEEPHP_PYTHON_LIBRARY}"
  TINKERHP_DEEPHP_CUDA_PROFILE "${TINKERHP_DEEPHP_CUDA_PROFILE}"
  TINKERHP_EFFECTIVE_BINARY_SUFFIX "${TINKERHP_EFFECTIVE_BINARY_SUFFIX}"
  TINKERHP_GPU_ARCHITECTURES "${TINKERHP_GPU_ARCHITECTURES_REPORT}"
  TINKERHP_DETECTED_CUDA_VERSION "${TINKERHP_DETECTED_CUDA_VERSION}"
  TINKERHP_ENABLE_PLUMED "${TINKERHP_ENABLE_PLUMED}"
  PLUMED_SOURCE_HOME "${PLUMED_SOURCE_HOME}"
  PLUMED_HOME "${PLUMED_HOME}"
  TINKERHP_PLUMED_LIBRARY "${TINKERHP_PLUMED_LIBRARY}"
  TINKERHP_PLUMED_KERNEL_LIBRARY "${TINKERHP_PLUMED_KERNEL_LIBRARY}"
  TINKERHP_ENABLE_COLVARS "${TINKERHP_ENABLE_COLVARS}"
  COLVARS_HOME "${COLVARS_HOME}"
  TCL_HOME "${TCL_HOME}"
  TINKERHP_COLVARS_TCL_INCLUDE_DIR "${TINKERHP_COLVARS_TCL_INCLUDE_DIR}"
  TINKERHP_COLVARS_TCL_LIBRARY "${TINKERHP_COLVARS_TCL_LIBRARY}"
  TINKERHP_COLVARS_MPI_VERSION "${TINKERHP_COLVARS_MPI_VERSION}"
  TINKERHP_COLVARS_MPI_CXX_LIBRARY "${TINKERHP_COLVARS_MPI_CXX_LIBRARY}"
  TINKERHP_COMMON_FORTRAN_FLAGS "${TINKERHP_COMMON_FORTRAN_FLAGS}"
  TINKERHP_CUDA_FORTRAN_FLAGS "${TINKERHP_CUDA_FORTRAN_FLAGS}"
  TINKERHP_CXX_FLAGS "${TINKERHP_CXX_FLAGS}"
  TINKERHP_CUDA_FLAGS "${TINKERHP_CUDA_FLAGS}"
  TINKERHP_MAIN_PREPROCESS_DEFINITIONS "${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}"
  TINKERHP_CUDA_PREPROCESS_DEFINITIONS "${TINKERHP_CUDA_PREPROCESS_DEFINITIONS}"
  TINKERHP_2DECOMP_PREPROCESS_DEFINITIONS "${TINKERHP_2DECOMP_PREPROCESS_DEFINITIONS}"
  TINKERHP_PLUMED_PREPROCESS_DEFINITIONS "${TINKERHP_PLUMED_PREPROCESS_DEFINITIONS}"
  TINKERHP_COLVARS_PREPROCESS_DEFINITIONS "${TINKERHP_COLVARS_PREPROCESS_DEFINITIONS}"
  CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}"
  TINKERHP_INSTALL_BINDIR "${TINKERHP_INSTALL_BINDIR}"
)

option(BUILD_TESTING "Build Tinker-HP tests." OFF)
include(CTest)
if(BUILD_TESTING)
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  # Dimension-prefixed labels (scope, claim, method) follow the test vocabulary
  # in GLOSSARY.md. APPEND keeps labels already set on a test.
  function(tinkerhp_label_test name)
    set_property(TEST "${name}" APPEND PROPERTY LABELS ${ARGN})
  endfunction()
  add_test(
    NAME tinkerhp-runtime-refactor-oracle-contract
    COMMAND "${Python3_EXECUTABLE}" -m unittest discover
      -s "${CMAKE_SOURCE_DIR}/tests"
      -p test_runtime_refactor_oracle.py
  )
  tinkerhp_label_test(tinkerhp-runtime-refactor-oracle-contract scope:unit claim:functional method:conformance)
  add_test(
    NAME tinkerhp-skip-gate-contract
    COMMAND "${Python3_EXECUTABLE}" -I -m unittest discover
      -s "${CMAKE_SOURCE_DIR}/tests"
      -p test_skip_gate.py
  )
  tinkerhp_label_test(tinkerhp-skip-gate-contract scope:unit claim:functional method:conformance)
  add_test(
    NAME tinkerhp-run-directory-contract
    COMMAND "${Python3_EXECUTABLE}" -I -m unittest discover
      -s "${CMAKE_SOURCE_DIR}/tests"
      -p test_run_directory.py
  )
  tinkerhp_label_test(tinkerhp-run-directory-contract scope:unit claim:functional method:conformance)
  add_test(
    NAME tinkerhp-static-invariants
    COMMAND "${Python3_EXECUTABLE}" -I -m unittest discover
      -s "${CMAKE_SOURCE_DIR}/tests/static"
      -p test_static_invariants.py
  )
  tinkerhp_label_test(tinkerhp-static-invariants scope:static claim:functional method:conformance)
  add_test(
    NAME tinkerhp-test-policy-lint
    COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_SOURCE_DIR}/tests/lint_test_policy.py"
  )
  tinkerhp_label_test(tinkerhp-test-policy-lint scope:static claim:functional method:conformance)
  add_test(
    NAME tinkerhp-mlpot-edge-contract
    COMMAND "${Python3_EXECUTABLE}" -m unittest discover
      -s "${CMAKE_SOURCE_DIR}/tests"
      -p test_mlpot_edge_contract.py
  )
  tinkerhp_label_test(tinkerhp-mlpot-edge-contract scope:unit claim:functional method:conformance)
  add_test(
    NAME tinkerhp-generated-dependency-closure
    COMMAND "${CMAKE_COMMAND}"
      -DTINKERHP_BUILD_DIR=${CMAKE_BINARY_DIR}
      -P "${CMAKE_SOURCE_DIR}/cmake/TinkerHPGeneratedDependencyValidation.cmake"
  )
  tinkerhp_label_test(tinkerhp-generated-dependency-closure scope:static claim:functional method:conformance)
  add_test(
    NAME tinkerhp-cmake-configuration-contract
    COMMAND "${CMAKE_COMMAND}"
      -DTINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR}
      -DTINKERHP_VALIDATION_DIR=${CMAKE_BINARY_DIR}/cmake-configuration-validation
      -P "${CMAKE_SOURCE_DIR}/cmake/TinkerHPConfigurationValidation.cmake"
  )
  tinkerhp_label_test(tinkerhp-cmake-configuration-contract scope:static claim:functional method:conformance)
  add_executable(tinkerhp-dynamic-cli-contract tests/test_dynamic_cli.f90)
  set_source_files_properties(tests/test_dynamic_cli.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-dynamic-cli-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-dynamic-cli-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-dynamic-cli-contract
    COMMAND "$<TARGET_FILE:tinkerhp-dynamic-cli-contract>"
  )
  tinkerhp_label_test(tinkerhp-dynamic-cli-contract scope:integration claim:functional method:conformance)
  add_test(
    NAME tinkerhp-dynamic-energy-format-fixed-contract
    COMMAND "$<TARGET_FILE:tinkerhp-dynamic-cli-contract>" fixed
  )
  tinkerhp_label_test(tinkerhp-dynamic-energy-format-fixed-contract scope:integration claim:functional method:conformance)
  add_test(
    NAME tinkerhp-dynamic-energy-format-scientific-contract
    COMMAND "$<TARGET_FILE:tinkerhp-dynamic-cli-contract>" scientific
  )
  tinkerhp_label_test(tinkerhp-dynamic-energy-format-scientific-contract scope:integration claim:functional method:conformance)
  set_tests_properties(
    tinkerhp-dynamic-cli-contract
    tinkerhp-dynamic-energy-format-fixed-contract
    tinkerhp-dynamic-energy-format-scientific-contract
    PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=."
    RUN_SERIAL TRUE
  )
  add_test(
    NAME tinkerhp-rattle-frame-refused
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_rattle_frame_refusal.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:dynamic>"
  )
  set_tests_properties(tinkerhp-rattle-frame-refused PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
  tinkerhp_label_test(tinkerhp-rattle-frame-refused scope:integration claim:functional method:failure-robustness)
  add_executable(tinkerhp-keyword-lookup-contract tests/test_keyword_lookup.f90)
  set_source_files_properties(tests/test_keyword_lookup.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-keyword-lookup-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-keyword-lookup-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-keyword-lookup-contract
    COMMAND "$<TARGET_FILE:tinkerhp-keyword-lookup-contract>"
  )
  tinkerhp_label_test(tinkerhp-keyword-lookup-contract scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-keyword-lookup-contract PROPERTIES
    ENVIRONMENT "TINKER_PARAMS=."
    RUN_SERIAL TRUE
  )
  add_test(
    NAME tinkerhp-fetch-key-compile-contract
    COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_SOURCE_DIR}/tests/test_fetch_key_contract.py"
      "${CMAKE_SOURCE_DIR}" "${CMAKE_Fortran_COMPILER}" "${TINKERHP_PRECISION}"
  )
  tinkerhp_label_test(tinkerhp-fetch-key-compile-contract scope:static claim:functional method:conformance)
  add_test(
    NAME tinkerhp-tinker-params-path-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_tinker_params_path.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:analyze>"
  )
  set_tests_properties(tinkerhp-tinker-params-path-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
  tinkerhp_label_test(tinkerhp-tinker-params-path-contract scope:integration claim:functional method:conformance)
  add_executable(tinkerhp-program-cli-contract tests/test_program_cli.f90)
  set_source_files_properties(tests/test_program_cli.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-program-cli-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-program-cli-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-program-cli-contract
    COMMAND "$<TARGET_FILE:tinkerhp-program-cli-contract>"
  )
  tinkerhp_label_test(tinkerhp-program-cli-contract scope:integration claim:functional method:conformance)
  if(TINKERHP_ENABLE_COLVARS)
    add_executable(tinkerhp-colvars-lifecycle-contract
      tests/test_colvars_lifecycle.f90)
    tinkerhp_configure_fortran_target(tinkerhp-colvars-lifecycle-contract
      "${TINKERHP_MAIN_MODULE_DIR}" "")
    target_link_libraries(tinkerhp-colvars-lifecycle-contract PRIVATE
      tinkerhp_core)
    foreach(rank_count IN ITEMS 1 2)
      add_test(
        NAME tinkerhp-colvars-lifecycle-contract-${rank_count}
        COMMAND mpirun -n ${rank_count}
          "$<TARGET_FILE:tinkerhp-colvars-lifecycle-contract>"
      )
      set_tests_properties(tinkerhp-colvars-lifecycle-contract-${rank_count}
        PROPERTIES
          ENVIRONMENT
            "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
          PROCESSORS ${rank_count}
          RUN_SERIAL TRUE
      )
      tinkerhp_label_test(tinkerhp-colvars-lifecycle-contract-${rank_count}
        scope:integration claim:functional method:conformance)
    endforeach()
    function(tinkerhp_add_colvars_runtime_test name program ranks)
      add_test(
        NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/test_colvars_runtime.py"
          --source-dir "${CMAKE_SOURCE_DIR}"
          --executable "$<TARGET_FILE:${program}>"
          --program "${program}"
          --ranks "${ranks}"
          ${ARGN}
      )
      set_tests_properties("${name}" PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS "${ranks}"
        RUN_SERIAL TRUE
        TIMEOUT 180
      )
      if(("--failure" IN_LIST ARGN) OR ("--config-failure" IN_LIST ARGN) OR ("--runtime-error" IN_LIST ARGN)
          OR ("--montecarlo" IN_LIST ARGN))
        tinkerhp_label_test("${name}" scope:integration claim:functional method:failure-robustness)
      else()
        tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
      endif()
    endfunction()
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-activation-1 dynamic 1)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-activation-2 dynamic 2)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-repeated-activation dynamic 1
      --repeat-finalize)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-failure-1 dynamic 1 --failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-failure-2 dynamic 2 --failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-config-failure-1 dynamic 1
      --config-failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-config-failure-2 dynamic 2
      --config-failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-error-1 dynamic 1 --runtime-error)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-runtime-error-2 dynamic 2 --runtime-error)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-activation-1 pimd 1)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-activation-2 pimd 2)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-activation-4 pimd 4)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-repeated-activation pimd 1
      --repeat-finalize)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-failure-1 pimd 1 --failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-failure-2 pimd 2 --failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-failure-4 pimd 4 --failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-config-failure-1 pimd 1
      --config-failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-config-failure-2 pimd 2
      --config-failure)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-error-1 pimd 1 --runtime-error)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-error-2 pimd 2 --runtime-error)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-pimd-runtime-error-4 pimd 4 --runtime-error)
    tinkerhp_add_colvars_runtime_test(tinkerhp-colvars-montecarlo-refused-1 dynamic 1 --montecarlo)
    function(tinkerhp_add_colvars_restart_test name program ranks)
      add_test(
        NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/test_colvars_restart.py"
          --source-dir "${CMAKE_SOURCE_DIR}"
          --executable "$<TARGET_FILE:${program}>"
          --program "${program}"
          --ranks "${ranks}"
          ${ARGN}
      )
      set_tests_properties("${name}" PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS "${ranks}"
        RUN_SERIAL TRUE
        TIMEOUT 300
      )
      tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
    endfunction()
    tinkerhp_add_colvars_restart_test(tinkerhp-colvars-restart-1 dynamic 1)
    tinkerhp_add_colvars_restart_test(tinkerhp-colvars-restart-2 dynamic 2)
    tinkerhp_add_colvars_restart_test(tinkerhp-colvars-restart-respa1-1 dynamic 1
      --integrator baoabrespa1)
    tinkerhp_add_colvars_restart_test(tinkerhp-colvars-pimd-restart-1 pimd 1)
    tinkerhp_add_colvars_restart_test(tinkerhp-colvars-pimd-restart-2 pimd 2)
    foreach(colvars_case harmonic-cubic harmonic-triclinic metadynamics lambda-abf
        timestep alchflambda)
      add_test(
        NAME "tinkerhp-colvars-${colvars_case}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/test_colvars_physics.py"
          --source-dir "${CMAKE_SOURCE_DIR}"
          --executable "$<TARGET_FILE:dynamic>"
          --case "${colvars_case}"
      )
      set_tests_properties("tinkerhp-colvars-${colvars_case}" PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS 1
        RUN_SERIAL TRUE
        TIMEOUT 300
      )
      if(colvars_case STREQUAL "alchflambda")
        tinkerhp_label_test("tinkerhp-colvars-${colvars_case}" scope:integration claim:functional method:failure-robustness)
      elseif(colvars_case MATCHES "^harmonic-")
        tinkerhp_label_test("tinkerhp-colvars-${colvars_case}" scope:integration claim:functional claim:numerical-regression method:conformance)
      else()
        tinkerhp_label_test("tinkerhp-colvars-${colvars_case}" scope:integration claim:functional method:conformance)
      endif()
    endforeach()
  endif()
  if(TINKERHP_ENABLE_PLUMED)
    function(tinkerhp_add_plumed_runtime_test name case ranks)
      set(_program dynamic)
      if(case STREQUAL "pimd-refused")
        set(_program pimd)
      endif()
      add_test(
        NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/test_plumed_runtime.py"
          --source-dir "${CMAKE_SOURCE_DIR}"
          --executable "$<TARGET_FILE:${_program}>"
          --case "${case}"
          --ranks "${ranks}"
      )
      set_tests_properties("${name}" PROPERTIES
        ENVIRONMENT
          "LD_LIBRARY_PATH=${PLUMED_HOME}/lib:$ENV{LD_LIBRARY_PATH};OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS 1
        RUN_SERIAL TRUE
        TIMEOUT 180
      )
      if(case MATCHES "-refused$")
        tinkerhp_label_test("${name}" scope:integration claim:functional method:failure-robustness)
      else()
        tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
      endif()
    endfunction()
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-runtime-activation-1 activation 1)
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-time-unit-1 time-unit 1)
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-committor-1 committor 1)
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-committor-2 committor 2)
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-committor-replicas-2 committor-replicas 2)
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-pimd-refused-1 pimd-refused 1)
    tinkerhp_add_plumed_runtime_test(tinkerhp-plumed-montecarlo-refused-1 montecarlo-refused 1)
  endif()
  # wrapping blocks (module wrapgroups): per molecule by default, joined by
  # WRAP-TOGETHER and by the Colvars groups that need whole coordinates
  set(_wrap_cases per-molecule keyword keyword-invalid)
  set(_wrap_environment "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader")
  if(TINKERHP_ENABLE_COLVARS)
    list(APPEND _wrap_cases colvars-rmsd colvars-rmsd-2 colvars-pimd-rmsd-2
      colvars-distance colvars-distance-center colvars-coordnum colvars-coordnum-center
      colvars-groupcoord)
  endif()
  if(TINKERHP_ENABLE_PLUMED)
    list(APPEND _wrap_cases plumed plumed-keyword)
    string(PREPEND _wrap_environment "LD_LIBRARY_PATH=${PLUMED_HOME}/lib:$ENV{LD_LIBRARY_PATH};")
  endif()
  foreach(wrap_case IN LISTS _wrap_cases)
    set(_wrap_program dynamic)
    if(wrap_case MATCHES "pimd")
      set(_wrap_program pimd)
    endif()
    set(_wrap_ranks 1)
    if(wrap_case MATCHES "-2$")
      set(_wrap_ranks 2)
    endif()
    add_test(
      NAME "tinkerhp-wrap-groups-${wrap_case}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_wrap_groups.py"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --executable "$<TARGET_FILE:${_wrap_program}>"
        --case "${wrap_case}"
    )
    set_tests_properties("tinkerhp-wrap-groups-${wrap_case}" PROPERTIES
      ENVIRONMENT "${_wrap_environment}"
      PROCESSORS ${_wrap_ranks}
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    tinkerhp_label_test("tinkerhp-wrap-groups-${wrap_case}" scope:integration claim:functional method:conformance)
  endforeach()
  add_test(
    NAME tinkerhp-smd-respa-time-step
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_smd_respa.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:dynamic>"
  )
  set_tests_properties(tinkerhp-smd-respa-time-step PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    TIMEOUT 180
  )
  tinkerhp_label_test(tinkerhp-smd-respa-time-step scope:integration claim:functional method:conformance)
  # PBCUNWRAP: unwrapped frames and PIMD Colvars centroid in sheared boxes
  set(_pbcunwrap_cases unwrap-orthogonal unwrap-monoclinic unwrap-triclinic
    wrap-orthogonal wrap-monoclinic wrap-triclinic unwrap-triclinic-dcd)
  if(TINKERHP_ENABLE_COLVARS)
    list(APPEND _pbcunwrap_cases pimd-triclinic)
  endif()
  foreach(pbcunwrap_case IN LISTS _pbcunwrap_cases)
    set(_pbcunwrap_program dynamic)
    if(pbcunwrap_case MATCHES "^pimd")
      set(_pbcunwrap_program pimd)
    endif()
    add_test(
      NAME "tinkerhp-pbcunwrap-${pbcunwrap_case}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_pbcunwrap.py"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --executable "$<TARGET_FILE:${_pbcunwrap_program}>"
        --case "${pbcunwrap_case}"
    )
    set_tests_properties("tinkerhp-pbcunwrap-${pbcunwrap_case}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    tinkerhp_label_test("tinkerhp-pbcunwrap-${pbcunwrap_case}" scope:integration claim:functional method:conformance)
  endforeach()
  # pimd refuses inactive atoms (ACTIVE, INACTIVE, SPHERE)
  add_test(
    NAME tinkerhp-pimd-inactive-refusal-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_pimd_inactive_refusal.py"
      --executable "$<TARGET_FILE:pimd>"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --mpi-launcher mpirun
  )
  tinkerhp_label_test(tinkerhp-pimd-inactive-refusal-contract
    scope:integration claim:functional method:failure-robustness)
  set_tests_properties(tinkerhp-pimd-inactive-refusal-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
  # CHG-CUTOFF, MPOLE-CUTOFF, MPOLE-TAPER and VIRNUM print that they have no effect
  add_test(
    NAME tinkerhp-no-effect-keyword-notices
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_no_effect_keywords.py"
      --executable "$<TARGET_FILE:dynamic>"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --mpi-launcher mpirun
  )
  tinkerhp_label_test(tinkerhp-no-effect-keyword-notices
    scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-no-effect-keyword-notices PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
  # SAVE-FORCE without ARCHIVE: one force file per frame
  add_test(
    NAME tinkerhp-save-force-snapshots
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_save_force.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:dynamic>"
  )
  set_tests_properties(tinkerhp-save-force-snapshots PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
  tinkerhp_label_test(tinkerhp-save-force-snapshots scope:integration claim:functional method:conformance)
  add_test(
    NAME tinkerhp-vdw-correction-truncate
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_vdw_correction_truncate.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --analyze "$<TARGET_FILE:analyze>"
      --testgrad "$<TARGET_FILE:testgrad>"
  )
  set_tests_properties(tinkerhp-vdw-correction-truncate PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 600
  )
  tinkerhp_label_test(tinkerhp-vdw-correction-truncate scope:integration claim:functional method:differential)
  # MORSE, MORSE4 and FLATBTM parameter lines without their last value
  add_test(
    NAME tinkerhp-bond-param-defaults
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_bond_param_defaults.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --analyze "$<TARGET_FILE:analyze>"
  )
  set_tests_properties(tinkerhp-bond-param-defaults PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 600
  )
  tinkerhp_label_test(tinkerhp-bond-param-defaults scope:integration claim:functional method:differential)
  add_test(
    NAME tinkerhp-gc-stride-usampling
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_gc_stride_usampling.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --analyze "$<TARGET_FILE:analyze>"
  )
  set_tests_properties(tinkerhp-gc-stride-usampling PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 300
  )
  tinkerhp_label_test(tinkerhp-gc-stride-usampling scope:integration claim:functional method:failure-robustness)
  add_test(
    NAME tinkerhp-minimize-xyz-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_minimize_xyz.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:minimize>"
      --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
      --report "${CMAKE_BINARY_DIR}/minimize-xyz-contract/report.json"
      --precision "${TINKERHP_PRECISION}"
      --backend "${TINKERHP_BACKEND}"
      --mpi-layout 1x1x1
  )
  tinkerhp_label_test(tinkerhp-minimize-xyz-contract scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-minimize-xyz-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 180
  )
  add_test(
    NAME tinkerhp-noversion-retired-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_noversion_retired.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:minimize>"
      --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
      --report "${CMAKE_BINARY_DIR}/noversion-retired-contract/report.json"
      --precision "${TINKERHP_PRECISION}"
      --backend "${TINKERHP_BACKEND}"
  )
  tinkerhp_label_test(tinkerhp-noversion-retired-contract scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-noversion-retired-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 400
  )
  add_test(
    NAME tinkerhp-testgrad-charge-energy-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_testgrad_charge_energy.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:testgrad>"
  )
  tinkerhp_label_test(tinkerhp-testgrad-charge-energy-contract scope:integration claim:functional claim:numerical-regression method:differential)
  set_tests_properties(tinkerhp-testgrad-charge-energy-contract PROPERTIES
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 600
  )
  # direct-field Thole damping of AMOEBA+ pairs whose smaller value is zero
  add_test(
    NAME tinkerhp-testgrad-direct-damping-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_testgrad_direct_damping.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:testgrad>"
  )
  tinkerhp_label_test(tinkerhp-testgrad-direct-damping-contract scope:integration claim:functional claim:numerical-regression method:differential)
  set_tests_properties(tinkerhp-testgrad-direct-damping-contract PROPERTIES
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 900
  )
  # torques of every local frame type against finite differences of energy()
  add_test(
    NAME tinkerhp-testgrad-local-frames-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_testgrad_local_frames.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --executable "$<TARGET_FILE:testgrad>"
  )
  tinkerhp_label_test(tinkerhp-testgrad-local-frames-contract scope:integration claim:functional claim:numerical-regression method:differential)
  set_tests_properties(tinkerhp-testgrad-local-frames-contract PROPERTIES
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 600
  )
  if(TINKERHP_PRECISION STREQUAL "MIXED")
    add_test(
      NAME tinkerhp-mdstat-skipped-energy-boundary-mixed
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/test_mdstat_energy_boundary.py"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --executable "$<TARGET_FILE:dynamic>"
        --mpi-launcher mpirun
    )
    tinkerhp_label_test(tinkerhp-mdstat-skipped-energy-boundary-mixed scope:integration claim:functional method:conformance)
    set_tests_properties(tinkerhp-mdstat-skipped-energy-boundary-mixed PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      SKIP_RETURN_CODE 77
      TIMEOUT 300
    )
  endif()
  # native bar and pibar over archives against analyze of the same build
  add_test(
    NAME tinkerhp-bar-states-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_bar_states.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --analyze "$<TARGET_FILE:analyze>"
      --bar "$<TARGET_FILE:bar>"
      --pibar "$<TARGET_FILE:pibar>"
      --mpi-launcher mpirun
  )
  tinkerhp_label_test(tinkerhp-bar-states-contract scope:integration claim:numerical-regression method:differential)
  set_tests_properties(tinkerhp-bar-states-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 900
  )
  # pressure control of the native dynamic and pimd programs (PRESSURE
  # ISOTROPIC, SEMIISO, ANISO): isotropic references of tests/data/barostat,
  # deformations of the box, layouts, restarts and refused keywords
  add_test(
    NAME tinkerhp-barostat-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_barostat.py"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --dynamic "$<TARGET_FILE:dynamic>"
      --pimd "$<TARGET_FILE:pimd>"
      --mpi-launcher mpirun
      --precision "${TINKERHP_PRECISION}"
  )
  tinkerhp_label_test(tinkerhp-barostat-contract scope:integration claim:functional claim:numerical-regression method:conformance)
  set_tests_properties(tinkerhp-barostat-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 1
    RUN_SERIAL TRUE
    SKIP_RETURN_CODE 77
    TIMEOUT 1800
  )
  if(TINKERHP_LINK_MODE STREQUAL "SHARED")
    # C interface of the shared core (include/tinkerhp.h) against the header,
    # the native programs of the same build and finite differences; with
    # PLUMED, also the COMMITTOR stop of thp_step; with PLUMED or Colvars,
    # their exchanges between two replicas
    set(_c_api_plumed)
    set(_c_api_colvars)
    if(TINKERHP_ENABLE_COLVARS)
      set(_c_api_colvars --colvars)
    endif()
    set(_c_api_environment "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader")
    if(TINKERHP_ENABLE_PLUMED)
      set(_c_api_plumed --plumed)
      list(PREPEND _c_api_environment "LD_LIBRARY_PATH=${PLUMED_HOME}/lib:$ENV{LD_LIBRARY_PATH}")
    endif()
    add_test(
      NAME tinkerhp-c-api-contract
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_c_api.py"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --library "$<TARGET_FILE:tinkerhp_core>"
        --analyze "$<TARGET_FILE:analyze>"
        --dynamic "$<TARGET_FILE:dynamic>"
        --mpi-launcher mpirun
        --precision "${TINKERHP_PRECISION}"
        ${_c_api_plumed}
        ${_c_api_colvars}
    )
    tinkerhp_label_test(tinkerhp-c-api-contract scope:integration claim:functional method:differential)
    set_tests_properties(tinkerhp-c-api-contract PROPERTIES
      ENVIRONMENT "${_c_api_environment}"
      PROCESSORS 1
      RUN_SERIAL TRUE
      SKIP_RETURN_CODE 77
      TIMEOUT 3600
    )
    if(TINKERHP_ENABLE_NN)
      # Deep-HP through the C interface against the native programs: the
      # library embeds the Python of its deep-hp environment, which runs the
      # script and its cases
      add_test(
        NAME tinkerhp-c-api-deephp-contract
        COMMAND "${TINKERHP_DEEPHP_PYTHON}" "${CMAKE_SOURCE_DIR}/tests/test_deephp.py"
          --source-dir "${CMAKE_SOURCE_DIR}"
          --library "$<TARGET_FILE:tinkerhp_core>"
          --analyze "$<TARGET_FILE:analyze>"
          --dynamic "$<TARGET_FILE:dynamic>"
          --mpi-launcher mpirun
          --precision "${TINKERHP_PRECISION}"
      )
      tinkerhp_label_test(tinkerhp-c-api-deephp-contract scope:integration claim:functional method:differential)
      set_tests_properties(tinkerhp-c-api-deephp-contract PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS 1
        RUN_SERIAL TRUE
        SKIP_RETURN_CODE 77
        TIMEOUT 1800
      )
    endif()
  endif()
  add_executable(tinkerhp-restart-contract tests/test_restart.f90)
  set_source_files_properties(tests/test_restart.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-restart-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-restart-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-restart-contract
    COMMAND "$<TARGET_FILE:tinkerhp-restart-contract>"
  )
  if(TINKERHP_PRECISION STREQUAL "DOUBLE")
    add_executable(tinkerhp-respa1-split tests/test_respa1_split.f90)
    set_source_files_properties(tests/test_respa1_split.f90 PROPERTIES
      Fortran_PREPROCESS ON)
    tinkerhp_configure_fortran_target(tinkerhp-respa1-split
      "${TINKERHP_MAIN_MODULE_DIR}" "")
    tinkerhp_add_preprocessor_definitions(tinkerhp-respa1-split
      ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
      ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
    )
    target_link_libraries(tinkerhp-respa1-split PRIVATE tinkerhp_core)
    add_executable(tinkerhp-lambda-fd tests/test_lambda_fd.f90)
    set_source_files_properties(tests/test_lambda_fd.f90 PROPERTIES
      Fortran_PREPROCESS ON)
    tinkerhp_configure_fortran_target(tinkerhp-lambda-fd
      "${TINKERHP_MAIN_MODULE_DIR}" "")
    tinkerhp_add_preprocessor_definitions(tinkerhp-lambda-fd
      ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
      ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
    )
    target_link_libraries(tinkerhp-lambda-fd PRIVATE tinkerhp_core)
    add_test(
      NAME tinkerhp-lambda-fd-amoebapcf
      COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-lambda-fd>"
        watersmall -k lambda_fd_amoebapcf.key
    )
    set_tests_properties(tinkerhp-lambda-fd-amoebapcf PROPERTIES
      WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/examples"
      ENVIRONMENT "TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    tinkerhp_label_test(tinkerhp-lambda-fd-amoebapcf scope:integration claim:functional claim:numerical-regression method:differential)
    # the same check with the long-range van der Waals correction, for a
    # decoupled and an annihilated ligand
    foreach(vcorr_case vcorr vcorr_annihilate)
      string(REPLACE "_" "-" vcorr_name "${vcorr_case}")
      add_test(
        NAME tinkerhp-lambda-fd-amoebapcf-${vcorr_name}
        COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-lambda-fd>"
          watersmall -k lambda_fd_amoebapcf_${vcorr_case}.key
      )
      set_tests_properties(tinkerhp-lambda-fd-amoebapcf-${vcorr_name} PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/examples"
        ENVIRONMENT "TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        RUN_SERIAL TRUE
        TIMEOUT 300
      )
      tinkerhp_label_test(tinkerhp-lambda-fd-amoebapcf-${vcorr_name} scope:integration claim:functional claim:numerical-regression method:differential)
    endforeach()
    foreach(split_case amoeba amoebapcf)
      add_test(
        NAME tinkerhp-respa1-split-${split_case}
        COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-respa1-split>"
          watersmall -k respa1_split_${split_case}.key
      )
      set_tests_properties(tinkerhp-respa1-split-${split_case} PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/examples"
        ENVIRONMENT "TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        RUN_SERIAL TRUE
        TIMEOUT 300
      )
      tinkerhp_label_test(tinkerhp-respa1-split-${split_case} scope:integration claim:functional claim:numerical-regression method:differential)
    endforeach()
  endif()
  tinkerhp_label_test(tinkerhp-restart-contract scope:integration claim:functional method:conformance)
  add_executable(tinkerhp-gamd-threshold-contract tests/test_gamd_threshold.f90)
  set_source_files_properties(tests/test_gamd_threshold.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-gamd-threshold-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-gamd-threshold-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-gamd-threshold-contract
    COMMAND "$<TARGET_FILE:tinkerhp-gamd-threshold-contract>"
  )
  tinkerhp_label_test(tinkerhp-gamd-threshold-contract scope:unit claim:functional method:conformance)
  add_executable(tinkerhp-smd-energy-contract tests/test_smd_energy.f90)
  set_source_files_properties(tests/test_smd_energy.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-smd-energy-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  tinkerhp_add_preprocessor_definitions(tinkerhp-smd-energy-contract
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
  target_link_libraries(tinkerhp-smd-energy-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-smd-energy-contract
    COMMAND "$<TARGET_FILE:tinkerhp-smd-energy-contract>"
  )
  tinkerhp_label_test(tinkerhp-smd-energy-contract scope:unit claim:functional claim:numerical-regression method:differential)
  add_executable(tinkerhp-amd-boost-contract tests/test_amd_boost.f90)
  set_source_files_properties(tests/test_amd_boost.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-amd-boost-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  tinkerhp_add_preprocessor_definitions(tinkerhp-amd-boost-contract
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
  target_link_libraries(tinkerhp-amd-boost-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-amd-boost-contract
    COMMAND "$<TARGET_FILE:tinkerhp-amd-boost-contract>"
  )
  tinkerhp_label_test(tinkerhp-amd-boost-contract scope:unit claim:functional claim:numerical-regression method:differential)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/tinkerhp-gamd-restart-contract-run")
  add_executable(tinkerhp-gamd-restart-contract tests/test_gamd_restart.f90)
  set_source_files_properties(tests/test_gamd_restart.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-gamd-restart-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  tinkerhp_add_preprocessor_definitions(tinkerhp-gamd-restart-contract
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
  target_link_libraries(tinkerhp-gamd-restart-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-gamd-restart-contract
    COMMAND "$<TARGET_FILE:tinkerhp-gamd-restart-contract>"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/tinkerhp-gamd-restart-contract-run"
  )
  tinkerhp_label_test(tinkerhp-gamd-restart-contract scope:unit claim:functional method:conformance)
  add_executable(tinkerhp-mdtraj-contract tests/test_mdtraj.f90)
  set_source_files_properties(tests/test_mdtraj.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-mdtraj-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-mdtraj-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-mdtraj-contract
    COMMAND "$<TARGET_FILE:tinkerhp-mdtraj-contract>"
  )
  tinkerhp_label_test(tinkerhp-mdtraj-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-mdtraj-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=."
  )
  add_test(
    NAME tinkerhp-replica-restart-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_replica_restart_contract.py"
      --executable "$<TARGET_FILE:dynamic>"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --mpi-launcher mpirun
  )
  tinkerhp_label_test(tinkerhp-replica-restart-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-replica-restart-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    TIMEOUT 180
  )
  # Registered only where the dc tolerance was measured: DOUBLE and MIXED+FPA.
  # The MIXED+FPA tolerance is calibrated from eight repeats (worst step 0.0363 kcal/mol).
  if(TINKERHP_PRECISION STREQUAL "DOUBLE" OR
     (TINKERHP_PRECISION STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA))
    set(tinkerhp_dc_restart_threshold 0.1)
    if(TINKERHP_PRECISION STREQUAL "MIXED")
      set(tinkerhp_dc_restart_threshold 0.12)
    endif()
    add_test(
      NAME tinkerhp-dc-restart-contract
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_dc_restart_contract.py"
        --executable "$<TARGET_FILE:dynamic>"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --mpi-launcher mpirun
        --energy-threshold ${tinkerhp_dc_restart_threshold}
    )
    tinkerhp_label_test(tinkerhp-dc-restart-contract scope:integration claim:functional claim:numerical-regression method:differential)
    set_tests_properties(tinkerhp-dc-restart-contract PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 900
    )
  endif()
  add_test(
    NAME tinkerhp-dc-respa1-refusal-contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_dc_refusal_contract.py"
      --executable "$<TARGET_FILE:dynamic>"
      --source-dir "${CMAKE_SOURCE_DIR}"
      --mpi-launcher mpirun
  )
  tinkerhp_label_test(tinkerhp-dc-respa1-refusal-contract scope:integration claim:functional method:failure-robustness)
  set_tests_properties(tinkerhp-dc-respa1-refusal-contract PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    TIMEOUT 120
  )
  # On the device, the dc solver skips the polarization with k-means blocks or
  # precomputed tensors: KPOLAR refuses CLUSTER-ALG 1 and PRECOMPUTE 1 with it.
  foreach(_dc_case IN ITEMS cluster-alg precompute)
    add_test(
      NAME tinkerhp-dc-${_dc_case}-refusal-contract
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_dc_refusal_contract.py"
        --executable "$<TARGET_FILE:dynamic>"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --mpi-launcher mpirun
        --case ${_dc_case}
    )
    tinkerhp_label_test(tinkerhp-dc-${_dc_case}-refusal-contract
      scope:integration claim:functional method:failure-robustness)
    set_tests_properties(tinkerhp-dc-${_dc_case}-refusal-contract PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 120
    )
  endforeach()
  # The dc and polar-alg 1 trajectories diverge chaotically after about 200 steps
  # (max gap 0.0299 / 0.0556 / 0.3458 kcal/mol in steps 1-100 / 101-200 / 201-300),
  # so the horizon stops at 200 steps; the threshold is about 3.6 times the worst gap.
  # MIXED+FPA: twelve plain-tree pairs give worst gaps of 0.058-0.067 / 0.120-0.146
  # kcal/mol in steps 1-100 / 101-200 (step-200 gap standard deviation 0.011), and
  # 0.29-0.87 in steps 201-300, so the same horizon applies with threshold 0.5.
  if(TINKERHP_ENABLE_DC_SCIENTIFIC_TEST AND
     (TINKERHP_PRECISION STREQUAL "DOUBLE" OR
      (TINKERHP_PRECISION STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA)))
    set(tinkerhp_dc_horizon_threshold 0.2)
    if(TINKERHP_PRECISION STREQUAL "MIXED")
      set(tinkerhp_dc_horizon_threshold 0.5)
    endif()
    add_test(
      NAME tinkerhp-scientific-dc-horizon-contract
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_dc_restart_contract.py"
        --executable "$<TARGET_FILE:dynamic>"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --mpi-launcher mpirun
        --steps 200
        --energy-threshold ${tinkerhp_dc_horizon_threshold}
    )
    tinkerhp_label_test(tinkerhp-scientific-dc-horizon-contract scope:integration claim:functional claim:numerical-regression method:differential)
    set_tests_properties(tinkerhp-scientific-dc-horizon-contract PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 1800
    )
  endif()
  add_executable(tinkerhp-initialization-contract tests/test_initialization.f90)
  set_source_files_properties(tests/test_initialization.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-initialization-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-initialization-contract PRIVATE tinkerhp_core)
  foreach(phase RANGE 1 12)
    add_test(
      NAME tinkerhp-initialization-contract-phase-${phase}
      COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-initialization-contract>" ${phase}
    )
    set_tests_properties(tinkerhp-initialization-contract-phase-${phase} PROPERTIES
      WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/examples"
      ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    )
    tinkerhp_label_test(tinkerhp-initialization-contract-phase-${phase}
      scope:integration claim:functional method:conformance
      method:failure-robustness)
  endforeach()
  add_executable(tinkerhp-parallel-contract tests/test_parallel.f90)
  set_source_files_properties(tests/test_parallel.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-parallel-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  tinkerhp_add_preprocessor_definitions(tinkerhp-parallel-contract
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
  target_link_libraries(tinkerhp-parallel-contract PRIVATE tinkerhp_core)
  add_executable(tinkerhp-parallel-topology-contract tests/test_parallel_topology.f90)
  set_source_files_properties(tests/test_parallel_topology.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-parallel-topology-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  tinkerhp_add_preprocessor_definitions(tinkerhp-parallel-topology-contract
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
  target_link_libraries(tinkerhp-parallel-topology-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-parallel-contract
    COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-parallel-contract>"
  )
  tinkerhp_label_test(tinkerhp-parallel-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-parallel-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;TINKER_ASYNC_COVER=1;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
  )
  foreach(stop_case direct direct_gpu short)
    add_test(
      NAME tinkerhp-parallel-skip-direct-stop-${stop_case}
      COMMAND bash "${CMAKE_SOURCE_DIR}/tests/expect_stop_message.sh"
        "does not support skip_direct"
        mpirun -n 1 "$<TARGET_FILE:tinkerhp-parallel-contract>"
    )
    tinkerhp_label_test(tinkerhp-parallel-skip-direct-stop-${stop_case} scope:integration claim:functional method:failure-robustness)
    set_tests_properties(tinkerhp-parallel-skip-direct-stop-${stop_case} PROPERTIES
      ENVIRONMENT "TINKERHP_PARALLEL_STOP_CASE=${stop_case};TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;TINKER_ASYNC_COVER=1;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    )
  endforeach()
  add_test(
    NAME tinkerhp-parallel-halo-contract
    COMMAND mpirun -n 2 "$<TARGET_FILE:tinkerhp-parallel-contract>"
  )
  tinkerhp_label_test(tinkerhp-parallel-halo-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-parallel-halo-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;TINKER_ASYNC_COVER=1;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 2
    RUN_SERIAL TRUE
  )
  add_test(
    NAME tinkerhp-parallel-root-exchange-contract
    COMMAND mpirun -n 4 "$<TARGET_FILE:tinkerhp-parallel-topology-contract>"
  )
  tinkerhp_label_test(tinkerhp-parallel-root-exchange-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-parallel-root-exchange-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 4
    RUN_SERIAL TRUE
  )
  add_executable(tinkerhp-parallel-release-contract tests/test_parallel_release.f90)
  set_source_files_properties(tests/test_parallel_release.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-parallel-release-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  tinkerhp_add_preprocessor_definitions(tinkerhp-parallel-release-contract
    ${TINKERHP_MAIN_PREPROCESS_DEFINITIONS}
    ${TINKERHP_OPENACC_PREPROCESS_DEFINITIONS}
  )
  target_link_libraries(tinkerhp-parallel-release-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-parallel-release-contract
    COMMAND mpirun -n 2 "$<TARGET_FILE:tinkerhp-parallel-release-contract>"
  )
  tinkerhp_label_test(tinkerhp-parallel-release-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-parallel-release-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    PROCESSORS 2
    RUN_SERIAL TRUE
  )
  add_executable(tinkerhp-mdevice-contract tests/test_mdevice.f90)
  set_source_files_properties(tests/test_mdevice.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-mdevice-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-mdevice-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-mdevice-contract
    COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-mdevice-contract>"
  )
  tinkerhp_label_test(tinkerhp-mdevice-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-mdevice-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
  )
  add_executable(tinkerhp-workspace-lifecycle-contract tests/test_workspace_lifecycle.f90)
  set_source_files_properties(tests/test_workspace_lifecycle.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-workspace-lifecycle-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-workspace-lifecycle-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-workspace-lifecycle-contract
    COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-workspace-lifecycle-contract>"
  )
  tinkerhp_label_test(tinkerhp-workspace-lifecycle-contract scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-workspace-lifecycle-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
  )
  add_executable(tinkerhp-pme-lifecycle-contract tests/test_pme_lifecycle.f90)
  set_source_files_properties(tests/test_pme_lifecycle.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-pme-lifecycle-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-pme-lifecycle-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-pme-lifecycle-contract
    COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-pme-lifecycle-contract>"
  )
  tinkerhp_label_test(tinkerhp-pme-lifecycle-contract scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-pme-lifecycle-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
  )
  add_executable(tinkerhp-structure-contract tests/test_structure.f90)
  set_source_files_properties(tests/test_structure.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-structure-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-structure-contract PRIVATE tinkerhp_core)
  add_test(
    NAME tinkerhp-structure-contract
    COMMAND mpirun -n 1 "$<TARGET_FILE:tinkerhp-structure-contract>"
  )
  tinkerhp_label_test(tinkerhp-structure-contract scope:integration claim:functional method:conformance method:failure-robustness)
  set_tests_properties(tinkerhp-structure-contract PROPERTIES
    ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=.;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
  )
  # State published by the order-neutral dispatch keyword readers, compared with
  # the state recorded before they moved to fetch_key (tests/state-audit).
  add_executable(tinkerhp-dispatch-reader-audit tests/test_dispatch_reader_audit.f90)
  set_source_files_properties(tests/test_dispatch_reader_audit.f90 PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-dispatch-reader-audit
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  target_link_libraries(tinkerhp-dispatch-reader-audit PRIVATE tinkerhp_core)
  foreach(_mode IN ITEMS light dynamic smd smdgroup)
    if(_mode STREQUAL "light")
      set(_launcher "")
    else()
      set(_launcher "mpirun;-n;1")
    endif()
    add_test(
      NAME tinkerhp-state-audit-${_mode}
      COMMAND "${CMAKE_COMMAND}"
        "-Daudit=$<TARGET_FILE:tinkerhp-dispatch-reader-audit>"
        -Dmode=${_mode}
        "-Dworkdir=${CMAKE_BINARY_DIR}/state-audit/${_mode}"
        "-Dreference=${CMAKE_SOURCE_DIR}/tests/state-audit/${_mode}.reference"
        "-Dlauncher=${_launcher}"
        -P "${CMAKE_SOURCE_DIR}/tests/run_state_audit.cmake"
    )
    tinkerhp_label_test(tinkerhp-state-audit-${_mode}
      scope:integration claim:functional method:differential)
    set_tests_properties(tinkerhp-state-audit-${_mode} PROPERTIES
      ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=${CMAKE_SOURCE_DIR}/params;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
  endforeach()
  # State published by the accumulating keyword readers (k* families, active,
  # kgeom, shakeup, kmlpot, qtb) and the order-dependent readers (cutoffs,
  # unitcell, kewald, cluster, ddnumber, mutate, kamd), compared with the state
  # recorded before they moved to count_key, fetch_key and fetch_key_record
  # (tests/state-audit).
  add_executable(tinkerhp-key-reader-audit
    tests/test_key_reader_audit.f90 tests/audit_emit.f90 tests/audit_bonded1.f90
    tests/audit_bonded2.f90 tests/audit_nonbonded.f90 tests/audit_misc.f90
    tests/audit_order.f90)
  set_source_files_properties(
    tests/test_key_reader_audit.f90 tests/audit_misc.f90 tests/audit_order.f90
    PROPERTIES
    Fortran_PREPROCESS ON)
  tinkerhp_configure_fortran_target(tinkerhp-key-reader-audit
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  set_target_properties(tinkerhp-key-reader-audit PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/key-reader-audit")
  target_link_libraries(tinkerhp-key-reader-audit PRIVATE tinkerhp_core)
  foreach(_mode IN ITEMS bonded1 bonded2 nonbonded misc order1 order2 groupselect)
    add_test(
      NAME tinkerhp-state-audit-${_mode}
      COMMAND "${CMAKE_COMMAND}"
        "-Daudit=$<TARGET_FILE:tinkerhp-key-reader-audit>"
        -Dmode=${_mode}
        "-Dworkdir=${CMAKE_BINARY_DIR}/state-audit/${_mode}"
        "-Dreference=${CMAKE_SOURCE_DIR}/tests/state-audit/${_mode}.reference"
        "-Dlauncher=mpirun;-n;1"
        -P "${CMAKE_SOURCE_DIR}/tests/run_state_audit.cmake"
    )
    tinkerhp_label_test(tinkerhp-state-audit-${_mode}
      scope:integration claim:functional method:differential)
    set_tests_properties(tinkerhp-state-audit-${_mode} PROPERTIES
      ENVIRONMENT "TINKERHP_SOURCE_DIR=${CMAKE_SOURCE_DIR};TINKER_PARAMS=${CMAKE_SOURCE_DIR}/params;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
  endforeach()
  # A RESTRAIN-PLANE row with an atom out of range, an axis other than X, Y or
  # Z, or the atom before the axis stops the run with its diagnostic.
  set(_plane_stop_dir "${CMAKE_BINARY_DIR}/state-audit/plane-stop")
  configure_file("${CMAKE_SOURCE_DIR}/examples/watersmall.xyz"
    "${_plane_stop_dir}/watersmall.xyz" COPYONLY)
  set(_plane_stop_atom_row "restrain-plane X 649 1.5")
  set(_plane_stop_axis_row "restrain-plane W 71 1.5")
  set(_plane_stop_order_row "restrain-plane 71 X 1.5 25.0 0.5")
  foreach(_case IN ITEMS atom axis order)
    add_test(
      NAME tinkerhp-state-audit-plane-stop-${_case}
      COMMAND bash "${CMAKE_SOURCE_DIR}/tests/expect_stop_message.sh"
        "RESTRAIN-PLANE Expects X, Y or Z"
        mpirun -n 1 "$<TARGET_FILE:tinkerhp-key-reader-audit>" plane-stop
        "${_plane_stop_${_case}_row}"
      WORKING_DIRECTORY "${_plane_stop_dir}"
    )
    tinkerhp_label_test(tinkerhp-state-audit-plane-stop-${_case}
      scope:integration claim:functional method:failure-robustness)
    set_tests_properties(tinkerhp-state-audit-plane-stop-${_case} PROPERTIES
      ENVIRONMENT "TINKER_PARAMS=${CMAKE_SOURCE_DIR}/params;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
  endforeach()
  # A BONDTYPE other than HARMONIC, MORSE, MORSE4 or FLATBTM stops the run.
  add_test(
    NAME tinkerhp-state-audit-bondtype-stop
    COMMAND bash "${CMAKE_SOURCE_DIR}/tests/expect_stop_message.sh"
      "BONDTYPE Must Be HARMONIC, MORSE, MORSE4 or FLATBTM"
      mpirun -n 1 "$<TARGET_FILE:tinkerhp-key-reader-audit>" plane-stop
      "bondtype morse3"
    WORKING_DIRECTORY "${_plane_stop_dir}"
  )
  tinkerhp_label_test(tinkerhp-state-audit-bondtype-stop
    scope:integration claim:functional method:failure-robustness)
  set_tests_properties(tinkerhp-state-audit-bondtype-stop PROPERTIES
    ENVIRONMENT "TINKER_PARAMS=${CMAKE_SOURCE_DIR}/params;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
  # The same comparison for lbfgs and minimize, which are programs: the report of
  # the optimizer and the files written, on two KEY files that hold the same
  # records in opposite orders.
  foreach(_case IN ITEMS minimize1 minimize2)
    add_test(
      NAME tinkerhp-state-audit-${_case}
      COMMAND "${CMAKE_COMMAND}"
        "-Dminimize=$<TARGET_FILE:minimize>"
        "-Dkey=${CMAKE_SOURCE_DIR}/tests/state-audit/${_case}.key"
        "-Dsource=${CMAKE_SOURCE_DIR}"
        "-Dworkdir=${CMAKE_BINARY_DIR}/state-audit/${_case}"
        "-Dreference=${CMAKE_SOURCE_DIR}/tests/state-audit/${_case}.reference"
        "-Dlauncher=mpirun;-n;1"
        -P "${CMAKE_SOURCE_DIR}/tests/run_minimize_audit.cmake"
    )
    tinkerhp_label_test(tinkerhp-state-audit-${_case}
      scope:integration claim:functional method:differential)
    set_tests_properties(tinkerhp-state-audit-${_case} PROPERTIES
      ENVIRONMENT "TINKER_PARAMS=${CMAKE_SOURCE_DIR}/params;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
  endforeach()
  add_executable(tinkerhp-vcouple-contract
    tests/test_vcouple_contract.f90 source/MOD_mutant.f90)
  tinkerhp_configure_fortran_target(tinkerhp-vcouple-contract
    "${TINKERHP_MAIN_MODULE_DIR}" "")
  set_target_properties(tinkerhp-vcouple-contract PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/vcouple-contract")
  add_test(
    NAME tinkerhp-vcouple-contract
    COMMAND "${CMAKE_COMMAND}"
      "-Dcontract=$<TARGET_FILE:tinkerhp-vcouple-contract>"
      -P "${CMAKE_SOURCE_DIR}/tests/run_vcouple_contract.cmake"
  )
  tinkerhp_label_test(tinkerhp-vcouple-contract scope:unit claim:functional method:conformance method:failure-robustness)
  foreach(_contract IN ITEMS
      tinkerhp-dynamic-cli-contract tinkerhp-colvars-lifecycle-contract
      tinkerhp-restart-contract tinkerhp-mdtraj-contract
      tinkerhp-initialization-contract tinkerhp-parallel-contract
      tinkerhp-parallel-topology-contract tinkerhp-parallel-release-contract
      tinkerhp-mdevice-contract tinkerhp-workspace-lifecycle-contract
      tinkerhp-pme-lifecycle-contract tinkerhp-structure-contract
      tinkerhp-dispatch-reader-audit)
    if(TARGET ${_contract})
      tinkerhp_keep_mpi_sentinels_local(${_contract})
    endif()
  endforeach()
  function(tinkerhp_add_dhfr_analyze_baseline suffix precision)
    set(_tinkerhp_analyze_features)
    if(precision STREQUAL "MIXED")
      list(APPEND _tinkerhp_analyze_features --feature FPA)
    endif()
    add_test(
      NAME "tinkerhp-scientific-analyze-dhfr-${suffix}-sequential"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile analyze-baseline
        --executable "$<TARGET_FILE:analyze>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision "${precision}"
        ${_tinkerhp_analyze_features}
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key dhfr2.key
        --primary-xyz dhfr2.xyz
        --replace-output-dir
        --output-dir "${CMAKE_BINARY_DIR}/scientific-test-contract/dhfr-analyze-${suffix}-sequential"
        -- dhfr2 -k dhfr2 E
    )
    set_tests_properties("tinkerhp-scientific-analyze-dhfr-${suffix}-sequential" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
      FIXTURES_SETUP "dhfr_analyze_${suffix}_sequential"
    )
    tinkerhp_label_test("tinkerhp-scientific-analyze-dhfr-${suffix}-sequential"
      scope:integration claim:functional method:conformance)
  endfunction()
  if(TINKERHP_PRECISION STREQUAL "DOUBLE")
    tinkerhp_add_dhfr_analyze_baseline(double DOUBLE)
    add_test(
      NAME tinkerhp-scientific-dynamic-bench6-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key bench6_r.key
        --primary-xyz bench6.xyz
        --restart bench6.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/bench6.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/bench6.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/bench6_r.double.dyn.ref"
        --output-root "${CMAKE_BINARY_DIR}/scientific-test-contract"
        -- bench6 50 2 20 2 300 -k bench6_r
    )
    tinkerhp_label_test(tinkerhp-scientific-dynamic-bench6-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-scientific-dynamic-bench6-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    add_test(
      NAME tinkerhp-scientific-dynamic-dhfr-b-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key dhfr2dyn_B.key
        --primary-xyz dhfr2dyn.xyz
        --restart dhfr2dyn.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/dhfr2dyn.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/dhfr2dyn.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/dhfr2dyn_B.double.dyn.ref"
        --energy-horizon 25
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/scientific-test-contract"
        -- dhfr2dyn 25 10 200 4 300 1.0 -k dhfr2dyn_B
    )
    tinkerhp_label_test(tinkerhp-scientific-dynamic-dhfr-b-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-scientific-dynamic-dhfr-b-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    add_test(
      NAME tinkerhp-scientific-dynamic-watersmall-amoebap-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap.double.dyn.ref"
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/scientific-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap.key
    )
    tinkerhp_label_test(tinkerhp-scientific-dynamic-watersmall-amoebap-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-scientific-dynamic-watersmall-amoebap-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    # Step PCG (polar-alg 60) reaches the cuGESVm callers and the Lanczos eigenvalue
    # path that no other maintained GPU run exercises. It solves the same dipoles as
    # polar-alg 1 to polar-eps, so the polar-alg 1 reference applies with a looser
    # threshold than the default. The worst relative gap is 1.6e-6 over 50 steps,
    # identical in three one-rank runs (one deterministic measurement, about 6 times
    # margin), and the printed Temperature through step 20 matched exactly.
    add_test(
      NAME tinkerhp-integration-dynamic-watersmall-amoebap-stepcg-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap_stepcg.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap.double.dyn.ref"
        --dynamic-energy-threshold 1e-5
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/integration-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap_stepcg.key
    )
    tinkerhp_label_test(tinkerhp-integration-dynamic-watersmall-amoebap-stepcg-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-integration-dynamic-watersmall-amoebap-stepcg-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    add_test(
      NAME tinkerhp-integration-dynamic-watersmall-amoebap-cf-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap_cf.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap_cf.double.dyn.ref"
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/integration-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap_cf.key
    )
    tinkerhp_label_test(tinkerhp-integration-dynamic-watersmall-amoebap-cf-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-integration-dynamic-watersmall-amoebap-cf-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    # The printed reference resolves 1e-7 (worst relative 3.8e-8) but not the
    # 2e-9 multi-rank DOUBLE threshold. 1e-7 is the threshold the one-rank
    # small-system run applies to the same reference.
    add_test(
      NAME tinkerhp-parallel-integration-dynamic-watersmall-amoebap-cf-2-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 2
        --mpi-layout 1x1x2
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap_cf.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap_cf.double.dyn.ref"
        --dynamic-energy-threshold 1e-7
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/integration-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap_cf.key
    )
    tinkerhp_label_test(tinkerhp-parallel-integration-dynamic-watersmall-amoebap-cf-2-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-parallel-integration-dynamic-watersmall-amoebap-cf-2-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 2
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    add_test(
      NAME tinkerhp-scientific-minimize-iceii-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile minimize
        --executable "$<TARGET_FILE:minimize>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key iceII-large-amoeba_b.key
        --primary-xyz iceII-large-amoeba.xyz
        --reference "${CMAKE_SOURCE_DIR}/examples/iceII-large-amoeba_b.double.min.ref"
        --output-root "${CMAKE_BINARY_DIR}/scientific-test-contract"
        -- iceII-large-amoeba.xyz 1.0 -k iceII-large-amoeba_b
    )
    tinkerhp_label_test(tinkerhp-scientific-minimize-iceii-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-scientific-minimize-iceii-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    add_test(
      NAME tinkerhp-scientific-minimize-watersmall-double
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile minimize-convergence
        --executable "$<TARGET_FILE:minimize>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap.key
        --primary-xyz watersmall.xyz
        --replace-output-dir
        --output-dir "${CMAKE_BINARY_DIR}/scientific-test-contract/watersmall-minimize-double-sequential"
        -- watersmall 1.0 -k watersmall_amoebap.key
    )
    tinkerhp_label_test(tinkerhp-scientific-minimize-watersmall-double scope:integration claim:functional method:conformance)
    set_tests_properties(tinkerhp-scientific-minimize-watersmall-double PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
      FIXTURES_SETUP watersmall_minimize_double_sequential
    )
    # examples/bar is out of the Git index: the gate skips a test whose required
    # input is neither present nor indexed (SKIP_RETURN_CODE 77).
    set(_tinkerhp_skip_gate "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/skip_gate.py")
    set(_tinkerhp_bar_examples "${CMAKE_SOURCE_DIR}/examples/bar")
    set(_tinkerhp_bar_output_root
      "${CMAKE_BINARY_DIR}/bar-scientific-test-contract")
    set(_tinkerhp_bar_fixtures
      --fixture watersmall1.xyz
      --fixture watersmall1.key
      --fixture watersmall1.dcd
      --fixture watersmall2.xyz
      --fixture watersmall2.key
      --fixture watersmall2.dcd
      --fixture water.prm)
    set(_tinkerhp_bar_required)
    foreach(_name IN LISTS _tinkerhp_bar_fixtures)
      if(NOT _name STREQUAL "--fixture")
        list(APPEND _tinkerhp_bar_required --require-input "${_tinkerhp_bar_examples}/${_name}")
      endif()
    endforeach()
    add_test(
      NAME tinkerhp-scientific-bar-mode1-double
      COMMAND ${_tinkerhp_skip_gate} ${_tinkerhp_bar_required} --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile bar
        --bar-mode mode1
        --executable "$<TARGET_FILE:bar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        ${_tinkerhp_bar_fixtures}
        --replace-output-dir
        --output-dir "${_tinkerhp_bar_output_root}/serial-mode1"
    )
    tinkerhp_label_test(tinkerhp-scientific-bar-mode1-double scope:integration claim:functional method:conformance)
    set_tests_properties(tinkerhp-scientific-bar-mode1-double PROPERTIES
      SKIP_RETURN_CODE 77
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 900
    )
    add_test(
      NAME tinkerhp-scientific-bar-mode2-double
      COMMAND ${_tinkerhp_skip_gate}
        --require-input "${_tinkerhp_bar_examples}/watersmall1.key"
        --require-input "${_tinkerhp_bar_examples}/watersmall.outbar2"
        --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile bar
        --bar-mode mode2
        --executable "$<TARGET_FILE:bar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        --fixture watersmall1.key
        --bar-input "${_tinkerhp_bar_output_root}/serial-mode1/workspace/watersmall1.bar"
        --reference "${CMAKE_SOURCE_DIR}/examples/bar/watersmall.outbar2"
        --replace-output-dir
        --output-dir "${_tinkerhp_bar_output_root}/serial-mode2"
    )
    tinkerhp_label_test(tinkerhp-scientific-bar-mode2-double scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-scientific-bar-mode2-double PROPERTIES
      SKIP_RETURN_CODE 77
      DEPENDS tinkerhp-scientific-bar-mode1-double
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    add_test(
      NAME tinkerhp-scientific-bar-parallel-consume-double
      COMMAND ${_tinkerhp_skip_gate} ${_tinkerhp_bar_required}
        --require-input "${_tinkerhp_bar_examples}/watersmall.outbar2"
        --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile bar
        --bar-mode parallel-consume
        --executable "$<TARGET_FILE:bar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 2
        --mpi-layout 1x1x2
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        ${_tinkerhp_bar_fixtures}
        --reference "${CMAKE_SOURCE_DIR}/examples/bar/watersmall.outbar2"
        --bar-reference-file "${_tinkerhp_bar_output_root}/serial-mode1/workspace/watersmall1.bar"
        --replace-output-dir
        --output-dir "${_tinkerhp_bar_output_root}/parallel-consume"
    )
    tinkerhp_label_test(tinkerhp-scientific-bar-parallel-consume-double scope:integration claim:functional claim:numerical-regression method:conformance method:differential)
    set_tests_properties(tinkerhp-scientific-bar-parallel-consume-double PROPERTIES
      SKIP_RETURN_CODE 77
      DEPENDS tinkerhp-scientific-bar-mode1-double
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 2
      RUN_SERIAL TRUE
      TIMEOUT 900
    )
    set(_tinkerhp_pibar_output_root
      "${CMAKE_BINARY_DIR}/pibar-scientific-test-contract")
    set(_tinkerhp_pibar_fixtures
      --fixture watersmall1.xyz
      --fixture watersmall1.key
      --fixture watersmall1.dcd
      --fixture watersmall1_beads001.dcd
      --fixture watersmall2.xyz
      --fixture watersmall2.key
      --fixture watersmall2.dcd
      --fixture watersmall2_beads001.dcd
      --fixture water.prm)
    set(_tinkerhp_pibar_required)
    foreach(_name IN LISTS _tinkerhp_pibar_fixtures)
      if(NOT _name STREQUAL "--fixture")
        list(APPEND _tinkerhp_pibar_required --require-input "${_tinkerhp_bar_examples}/${_name}")
      endif()
    endforeach()
    add_test(
      NAME tinkerhp-scientific-pibar-mode1-double
      COMMAND ${_tinkerhp_skip_gate} ${_tinkerhp_pibar_required} --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pibar
        --bar-mode mode1
        --executable "$<TARGET_FILE:pibar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        ${_tinkerhp_pibar_fixtures}
        --replace-output-dir
        --output-dir "${_tinkerhp_pibar_output_root}/mode1"
    )
    tinkerhp_label_test(tinkerhp-scientific-pibar-mode1-double scope:integration claim:functional method:conformance)
    set_tests_properties(tinkerhp-scientific-pibar-mode1-double PROPERTIES
      SKIP_RETURN_CODE 77
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 900
    )
    add_test(
      NAME tinkerhp-scientific-pibar-mode2-double
      COMMAND ${_tinkerhp_skip_gate}
        --require-input "${_tinkerhp_bar_examples}/watersmall1.xyz"
        --require-input "${_tinkerhp_bar_examples}/watersmall1.key"
        --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pibar
        --bar-mode mode2
        --executable "$<TARGET_FILE:pibar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        --fixture watersmall1.xyz
        --fixture watersmall1.key
        --bar-input "${_tinkerhp_pibar_output_root}/mode1/workspace/watersmall1.bar"
        --replace-output-dir
        --output-dir "${_tinkerhp_pibar_output_root}/mode2"
    )
    tinkerhp_label_test(tinkerhp-scientific-pibar-mode2-double scope:integration claim:functional method:conformance)
    set_tests_properties(tinkerhp-scientific-pibar-mode2-double PROPERTIES
      SKIP_RETURN_CODE 77
      DEPENDS tinkerhp-scientific-pibar-mode1-double
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    add_test(
      NAME tinkerhp-functional-pibar-invalid-mode-double
      COMMAND ${_tinkerhp_skip_gate}
        --require-input "${_tinkerhp_bar_examples}/watersmall1.xyz"
        --require-input "${_tinkerhp_bar_examples}/watersmall1.key"
        --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pibar
        --bar-mode mode1
        --executable "$<TARGET_FILE:pibar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        --fixture watersmall1.xyz
        --fixture watersmall1.key
        --expected-returncode -1
        --expected-diagnostic "PIBAR mode must be 1 or 2"
        --replace-output-dir
        --output-dir "${_tinkerhp_pibar_output_root}/invalid-mode"
        -- 3
    )
    tinkerhp_label_test(tinkerhp-functional-pibar-invalid-mode-double scope:integration claim:functional method:failure-robustness)
    set_tests_properties(tinkerhp-functional-pibar-invalid-mode-double PROPERTIES
      SKIP_RETURN_CODE 77
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    add_test(
      NAME tinkerhp-functional-pibar-missing-bar-double
      COMMAND ${_tinkerhp_skip_gate}
        --require-input "${_tinkerhp_bar_examples}/watersmall1.xyz"
        --require-input "${_tinkerhp_bar_examples}/watersmall1.key"
        --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pibar
        --bar-mode mode2
        --executable "$<TARGET_FILE:pibar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        --fixture watersmall1.xyz
        --fixture watersmall1.key
        --bar-input "${_tinkerhp_pibar_output_root}/mode1/workspace/watersmall1.bar"
        --expected-returncode -1
        --expected-diagnostic "BAR file not found"
        --replace-output-dir
        --output-dir "${_tinkerhp_pibar_output_root}/missing-bar"
        -- 2 missing false 1 100 1 1 100 1
    )
    tinkerhp_label_test(tinkerhp-functional-pibar-missing-bar-double scope:integration claim:functional method:failure-robustness)
    set_tests_properties(tinkerhp-functional-pibar-missing-bar-double PROPERTIES
      SKIP_RETURN_CODE 77
      DEPENDS tinkerhp-scientific-pibar-mode1-double
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
    add_test(
      NAME tinkerhp-functional-pibar-malformed-bar-double
      COMMAND ${_tinkerhp_skip_gate}
        --require-input "${_tinkerhp_bar_examples}/watersmall1.xyz"
        --require-input "${_tinkerhp_bar_examples}/watersmall1.key"
        --require-input "${_tinkerhp_bar_examples}/watersmall1_malformed.bar"
        --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pibar
        --bar-mode mode2
        --executable "$<TARGET_FILE:pibar>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision DOUBLE
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/bar"
        --key watersmall1.key
        --primary-xyz watersmall1.xyz
        --fixture watersmall1.xyz
        --fixture watersmall1.key
        --bar-input "${CMAKE_SOURCE_DIR}/examples/bar/watersmall1_malformed.bar"
        --expected-returncode -1
        --expected-diagnostic "Invalid BAR file"
        --replace-output-dir
        --output-dir "${_tinkerhp_pibar_output_root}/malformed-bar"
        -- 2 watersmall1_malformed false 1 100 1 1 100 1
    )
    tinkerhp_label_test(tinkerhp-functional-pibar-malformed-bar-double scope:integration claim:functional method:failure-robustness)
    set_tests_properties(tinkerhp-functional-pibar-malformed-bar-double PROPERTIES
      SKIP_RETURN_CODE 77
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
  endif()
  if(TINKERHP_PRECISION STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA)
    tinkerhp_add_dhfr_analyze_baseline(fpa MIXED)
    add_test(
      NAME tinkerhp-scientific-minimize-watersmall-fpa
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile minimize-convergence
        --executable "$<TARGET_FILE:minimize>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --feature FPA
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap.key
        --primary-xyz watersmall.xyz
        --replace-output-dir
        --output-dir "${CMAKE_BINARY_DIR}/scientific-test-contract/watersmall-minimize-fpa-sequential"
        -- watersmall 1.0 -k watersmall_amoebap.key
    )
    tinkerhp_label_test(tinkerhp-scientific-minimize-watersmall-fpa scope:integration claim:functional method:conformance)
    set_tests_properties(tinkerhp-scientific-minimize-watersmall-fpa PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 300
      FIXTURES_SETUP watersmall_minimize_fpa_sequential
    )
    add_test(
      NAME tinkerhp-scientific-dynamic-bench6-fpa
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --feature FPA
        --dynamic-energy-threshold 1e-4
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key bench6_r.key
        --primary-xyz bench6.xyz
        --restart bench6.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/bench6.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/bench6.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/bench6_r.fpa.dyn.ref"
        --output-root "${CMAKE_BINARY_DIR}/scientific-test-contract"
        -- bench6 50 2 20 2 300 -k bench6_r
    )
    tinkerhp_label_test(tinkerhp-scientific-dynamic-bench6-fpa scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-scientific-dynamic-bench6-fpa PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    # Charge-flux gate for the MIXED+FPA route. The 1e-4 relative threshold
    # follows the bench6 FPA override. Repeated runs of this binary differ from
    # this reference by 1.5e-5 to 2.1e-5 (relative total energy). The
    # printed-Temperature gate is exact. No flake is recorded for this test.
    add_test(
      NAME tinkerhp-integration-dynamic-watersmall-amoebap-cf-fpa
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --feature FPA
        --dynamic-energy-threshold 1e-4
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap_cf.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap_cf.fpa.dyn.ref"
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/integration-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap_cf.key
    )
    tinkerhp_label_test(tinkerhp-integration-dynamic-watersmall-amoebap-cf-fpa scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-integration-dynamic-watersmall-amoebap-cf-fpa PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    # Step PCG (polar-alg 60) gate for the MIXED+FPA route, one rank: the cuGESVm
    # callers, the Lanczos eigenvalue path and the cuSolver/cuBLAS handles that
    # `final` releases. The reference is the mean of 60 plain-tree runs (FPA runs
    # are not repeatable: total-energy standard deviation about 5e-6 relative).
    # Runs differ from it by at most 2.1e-5 over 50 steps, so the 1e-4 threshold
    # (the other one-rank FPA gates' value) is about 20 standard deviations and
    # 5 times the worst gap. The printed Temperature differs by at most 0.01 K,
    # the inclusive serial MIXED tolerance.
    add_test(
      NAME tinkerhp-integration-dynamic-watersmall-amoebap-stepcg-fpa
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --feature FPA
        --dynamic-energy-threshold 1e-4
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap_stepcg.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap_stepcg.fpa.dyn.ref"
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/integration-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap_stepcg.key
    )
    tinkerhp_label_test(tinkerhp-integration-dynamic-watersmall-amoebap-stepcg-fpa scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-integration-dynamic-watersmall-amoebap-stepcg-fpa PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    # Two-rank MIXED+FPA charge-flux gate. --dynamic-energy-threshold feeds the
    # reference-precision gate only; the parallel MIXED/FPA tiers do the energy
    # comparison, so both segment thresholds are overridden to the same 1e-4.
    add_test(
      NAME tinkerhp-parallel-integration-dynamic-watersmall-amoebap-cf-2-fpa
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 2
        --mpi-layout 1x1x2
        --feature FPA
        --dynamic-energy-threshold 1e-4
        --dynamic-parallel-initial-threshold 1e-4
        --dynamic-parallel-tail-threshold 1e-4
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_amoebap_cf.key
        --primary-xyz watersmall.xyz
        --restart watersmall.dyn
        --restart-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --format-reference "${CMAKE_SOURCE_DIR}/examples/watersmall.dyn"
        --reference "${CMAKE_SOURCE_DIR}/examples/watersmall_amoebap_cf.fpa.dyn.ref"
        --energy-horizon 50
        --temperature-horizon 20
        --output-root "${CMAKE_BINARY_DIR}/integration-test-contract"
        -- watersmall 50 2 200 2 300 -k watersmall_amoebap_cf.key
    )
    tinkerhp_label_test(tinkerhp-parallel-integration-dynamic-watersmall-amoebap-cf-2-fpa scope:integration claim:functional claim:numerical-regression method:conformance)
    set_tests_properties(tinkerhp-parallel-integration-dynamic-watersmall-amoebap-cf-2-fpa PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 2
      RUN_SERIAL TRUE
      TIMEOUT 300
    )
  endif()
  function(tinkerhp_add_pimd_watersmall_scientific_test
      name ranks precision output_root target_temperature)
    set(extra_arguments)
    if(precision STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA)
      list(APPEND extra_arguments --feature FPA)
    endif()
    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pimd
        --executable "$<TARGET_FILE:pimd>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision "${precision}"
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks "${ranks}"
        --mpi-layout auto
        ${extra_arguments}
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/RPMD"
        --key watersmall.key
        --primary-xyz watersmall.xyz
        --reference "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/RPMD/watersmall.double.pimd.ref"
        --centroid-temperature-target "${target_temperature}"
        --output-root "${output_root}"
        -- watersmall 1000 2 20 2 300
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS "${ranks}"
      RUN_SERIAL TRUE
      TIMEOUT 120
    )
    tinkerhp_label_test("${name}"
      scope:integration claim:functional claim:scientific-result method:conformance)
  endfunction()
  function(tinkerhp_add_pimd_layout_test name precision reference output_root)
    set(feature_arguments ${ARGN})
    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pimd-layout
        --executable "$<TARGET_FILE:pimd>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision "${precision}"
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 4
        --mpi-layout 2-bead-groups/2-spatial-ranks
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/RPMD"
        --key watersmall_b2.key
        --primary-xyz watersmall.xyz
        --reference "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/RPMD/${reference}"
        ${feature_arguments}
        --energy-horizon 50
        --output-root "${output_root}"
        -- watersmall 50 2 20 2 300 -k watersmall_b2
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 4
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    tinkerhp_label_test("${name}"
      scope:integration claim:functional claim:numerical-regression
      method:conformance method:differential)
  endfunction()
  function(tinkerhp_add_analyze_beads_watersmall_functional_test name precision output_root)
    set(extra_arguments)
    if(precision STREQUAL "MIXED")
      list(APPEND extra_arguments --feature FPA)
    endif()
    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile analyze-beads
        --executable "$<TARGET_FILE:analyze_beads>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision "${precision}"
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout auto
        ${extra_arguments}
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/RPMD"
        --key watersmall.key
        --primary-xyz watersmall.xyz
        --bead-archive-source watersmall.xyz
        --bead-archive-count 32
        --output-root "${output_root}"
        -- watersmall E 300
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 120
    )
    tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
  endfunction()
  function(tinkerhp_add_mlpot_only_analyze_integration_test name precision ranks output_root fixture)
    set(feature_arguments)
    set(comparison_arguments)
    if(precision STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA)
      list(APPEND feature_arguments --feature FPA)
    endif()
    if(TINKERHP_ENABLE_COLVARS)
      list(APPEND feature_arguments --feature COLVARS)
    endif()

    if(ranks EQUAL 1)
      set(profile analyze-baseline)
      set(mpi_layout 1x1x1)
      set(output_dir "${output_root}/one-rank")
      set(labels "scope:integration;claim:functional;method:conformance")
      set(fixture_property FIXTURES_SETUP "${fixture}")
    else()
      set(profile analyze)
      set(mpi_layout 1x1x2)
      set(output_dir "${output_root}/two-ranks")
      set(labels
        "scope:integration;claim:functional;claim:numerical-regression;method:differential")
      set(fixture_property FIXTURES_REQUIRED "${fixture}")
      set(comparison_arguments
        --sequential-report "${output_root}/one-rank/report.json"
        --expected-decomposition auto)
      if(precision STREQUAL "DOUBLE")
        # The model returns float32 atomic energies and its GPU kernels do not add them in
        # a fixed order, so repeated runs of the same build differ by up to 4.2e-10
        # relative (one rank, 20 runs) and 4.0e-10 (two ranks, 20 runs); the widest gap
        # between any two of the 40 runs is 7.6e-10. 5e-9 leaves about 6 times margin.
        list(APPEND comparison_arguments --analyze-energy-threshold 5e-9)
      endif()
    endif()

    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile "${profile}"
        --executable "$<TARGET_FILE:analyze>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision "${precision}"
        ${feature_arguments}
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks "${ranks}"
        --mpi-layout "${mpi_layout}"
        ${comparison_arguments}
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key watersmall_ml.key
        --primary-xyz watersmall.xyz
        --fixture watersmall.xyz
        --fixture watersmall_ml.key
        --model-file "${CMAKE_SOURCE_DIR}/ml_models/ani2x.fnx"
        --replace-output-dir
        --output-dir "${output_dir}"
        -- watersmall E -k watersmall_ml.key
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS "${ranks}"
      RUN_SERIAL TRUE
      TIMEOUT 180
      ${fixture_property}
    )
    tinkerhp_label_test("${name}" ${labels})
  endfunction()
  function(tinkerhp_add_pimd_piqtb_functional_test name output_root)
    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pimd-piqtb
        --executable "$<TARGET_FILE:pimd>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 4
        --mpi-layout auto
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/QTB"
        --key watersmall_pimd.key
        --primary-xyz watersmall.xyz
        --output-root "${output_root}"
        -- watersmall 1 2 2 2 300 -k watersmall_pimd
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 4
      RUN_SERIAL TRUE
      TIMEOUT 120
    )
    tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
  endfunction()
  function(tinkerhp_add_pimd_restart_test name ranks precision case output_root)
    set(extra_arguments)
    set(command_tail watersmall 1 2 2 2 300)
    if(TINKERHP_ENABLE_COLVARS)
      list(APPEND extra_arguments --feature COLVARS)
    endif()
    if(precision STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA)
      list(APPEND extra_arguments --feature FPA)
    endif()
    if(case STREQUAL "resumed")
      set(command_tail watersmall 2 2 0.002 2 300)
      list(APPEND extra_arguments
        --expected-bead-loads 32
        --expected-bead-rewrites 32)
    elseif(case STREQUAL "missing")
      list(APPEND extra_arguments
        --bead-restart-missing 17
        --expected-bead-loads 0
        --expected-returncode -1
        --expected-diagnostic "not all beads can be restarted")
    elseif(case STREQUAL "malformed")
      list(APPEND extra_arguments
        --bead-restart-malformed 17
        --expected-bead-loads 17
        --expected-returncode -1
        --expected-diagnostic "Malformed DYN restart")
    else()
      list(APPEND extra_arguments --expected-bead-loads 32)
    endif()
    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile pimd-restart
        --executable "$<TARGET_FILE:pimd>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision "${precision}"
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks "${ranks}"
        --mpi-layout auto
        ${extra_arguments}
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples/NQE/liquid_water/RPMD"
        --key watersmall.key
        --primary-xyz watersmall.xyz
        --bead-restart-count 32
        --output-root "${output_root}"
        -- ${command_tail}
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS "${ranks}"
      RUN_SERIAL TRUE
      TIMEOUT 120
    )
    if(case STREQUAL "missing" OR case STREQUAL "malformed")
      tinkerhp_label_test("${name}" scope:integration claim:functional method:failure-robustness)
    else()
      tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
    endif()
  endfunction()
  function(tinkerhp_add_pimd_dcd_contract name)
    add_test(
      NAME "${name}"
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_pimd_dcd_contract.py"
        --source-dir "${CMAKE_SOURCE_DIR}"
        --executable "$<TARGET_FILE:pimd>"
        --mpi-launcher mpirun
        --mpi-ranks 2
    )
    set_tests_properties("${name}" PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 2
      RUN_SERIAL TRUE
      TIMEOUT 180
    )
    tinkerhp_label_test("${name}" scope:integration claim:functional method:conformance)
  endfunction()
  if(TINKERHP_PRECISION STREQUAL "DOUBLE")
    tinkerhp_add_pimd_dcd_contract(tinkerhp-pimd-dcd-contract)
    tinkerhp_add_pimd_watersmall_scientific_test(
      tinkerhp-scientific-pimd-watersmall-double 1 DOUBLE
      "${CMAKE_BINARY_DIR}/scientific-test-contract" 300)
    tinkerhp_add_analyze_beads_watersmall_functional_test(
      tinkerhp-functional-analyze-beads-watersmall-double DOUBLE
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-complete-double 1 DOUBLE complete
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-resumed-double 1 DOUBLE resumed
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-missing-double 1 DOUBLE missing
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-malformed-double 1 DOUBLE malformed
      "${CMAKE_BINARY_DIR}/functional-test-contract")
  elseif(TINKERHP_PRECISION STREQUAL "MIXED")
    tinkerhp_add_pimd_dcd_contract(tinkerhp-pimd-dcd-contract-mixed)
    tinkerhp_add_pimd_watersmall_scientific_test(
      tinkerhp-scientific-pimd-watersmall-mixed 1 MIXED
      "${CMAKE_BINARY_DIR}/scientific-test-contract" 300)
    if(TINKERHP_ENABLE_FPA)
      tinkerhp_add_analyze_beads_watersmall_functional_test(
        tinkerhp-functional-analyze-beads-watersmall-fpa MIXED
        "${CMAKE_BINARY_DIR}/functional-test-contract")
    endif()
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-complete-mixed 1 MIXED complete
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-resumed-mixed 1 MIXED resumed
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-missing-mixed 1 MIXED missing
      "${CMAKE_BINARY_DIR}/functional-test-contract")
    tinkerhp_add_pimd_restart_test(
      tinkerhp-functional-pimd-restart-malformed-mixed 1 MIXED malformed
      "${CMAKE_BINARY_DIR}/functional-test-contract")
  endif()
  if(TINKERHP_ENABLE_NN)
    if(TINKERHP_PRECISION STREQUAL "DOUBLE")
      set(_tinkerhp_mlpot_analyze_precision_tag double)
    elseif(TINKERHP_ENABLE_FPA)
      set(_tinkerhp_mlpot_analyze_precision_tag fpa)
    else()
      set(_tinkerhp_mlpot_analyze_precision_tag mixed)
    endif()
    set(_tinkerhp_mlpot_analyze_variant "nn-${_tinkerhp_mlpot_analyze_precision_tag}")
    if(TINKERHP_ENABLE_COLVARS)
      set(_tinkerhp_mlpot_analyze_variant
        "nn-colvars-${_tinkerhp_mlpot_analyze_precision_tag}")
    endif()
    set(_tinkerhp_mlpot_analyze_test_prefix
      "tinkerhp-functional-analyze-mlpot-only-watersmall-${_tinkerhp_mlpot_analyze_variant}")
    set(_tinkerhp_mlpot_analyze_output_root
      "${CMAKE_BINARY_DIR}/mlpot-only-analyze-${_tinkerhp_mlpot_analyze_variant}")
    set(_tinkerhp_mlpot_analyze_fixture
      "mlpot_only_analyze_${_tinkerhp_mlpot_analyze_variant}_one_rank")
    tinkerhp_add_mlpot_only_analyze_integration_test(
      "${_tinkerhp_mlpot_analyze_test_prefix}-one-rank"
      "${TINKERHP_PRECISION}" 1 "${_tinkerhp_mlpot_analyze_output_root}"
      "${_tinkerhp_mlpot_analyze_fixture}")
    tinkerhp_add_mlpot_only_analyze_integration_test(
      "${_tinkerhp_mlpot_analyze_test_prefix}-two-ranks"
      "${TINKERHP_PRECISION}" 2 "${_tinkerhp_mlpot_analyze_output_root}"
      "${_tinkerhp_mlpot_analyze_fixture}")
  endif()
  if(TINKERHP_ENABLE_PERFORMANCE_TESTS
      AND TINKERHP_PRECISION STREQUAL "MIXED"
      AND TINKERHP_ENABLE_FPA)
    add_test(
      NAME tinkerhp-performance-dynamic-dhfr-b-fpa
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
        --profile dynamic-performance
        --executable "$<TARGET_FILE:dynamic>"
        --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
        --precision MIXED
        --backend GPU
        --mpi-launcher mpirun
        --mpi-ranks 1
        --mpi-layout 1x1x1
        --feature FPA
        --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
        --key dhfr2dyn_B_perf.key
        --primary-xyz dhfr2dyn.xyz
        --restart dhfr2dyn.dyn
        --reference "${CMAKE_SOURCE_DIR}/examples/dhfr2dyn_B_perf.fpa.dyn.ref"
        --output-root "${CMAKE_BINARY_DIR}/performance-test-contract"
        --keep-output
        -- dhfr2dyn 5000 10 200 2 300 -k dhfr2dyn_B_perf
    )
    set_tests_properties(tinkerhp-performance-dynamic-dhfr-b-fpa PROPERTIES
      ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
      PROCESSORS 1
      RUN_SERIAL TRUE
      TIMEOUT 900
    )
    tinkerhp_label_test(tinkerhp-performance-dynamic-dhfr-b-fpa
      scope:integration claim:functional claim:performance method:conformance
      performance)
  endif()
  if(TINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS)
    set(_tinkerhp_parallel_scientific_output_root
      "${CMAKE_BINARY_DIR}/parallel-scientific-test-contract")
    function(tinkerhp_add_parallel_dhfr_analyze_test suffix precision sequential_fixture)
      set(_tinkerhp_analyze_features)
      if(precision STREQUAL "MIXED")
        list(APPEND _tinkerhp_analyze_features --feature FPA)
      endif()
      add_test(
        NAME "tinkerhp-parallel-scientific-analyze-dhfr-${suffix}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
          --profile analyze
          --executable "$<TARGET_FILE:analyze>"
          --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
          --precision "${precision}"
          ${_tinkerhp_analyze_features}
          --backend GPU
          --mpi-launcher mpirun
          --mpi-ranks 2
          --mpi-layout 1x1x2
          --sequential-report "${CMAKE_BINARY_DIR}/scientific-test-contract/dhfr-analyze-${suffix}-sequential/report.json"
          --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
          --key dhfr2.key
          --primary-xyz dhfr2.xyz
          --expected-decomposition auto
          --output-root "${_tinkerhp_parallel_scientific_output_root}"
          -- dhfr2 -k dhfr2 E
      )
      set_tests_properties("tinkerhp-parallel-scientific-analyze-dhfr-${suffix}" PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS 2
        RUN_SERIAL TRUE
        TIMEOUT 180
        FIXTURES_REQUIRED "${sequential_fixture}"
      )
      tinkerhp_label_test("tinkerhp-parallel-scientific-analyze-dhfr-${suffix}"
        scope:integration claim:functional claim:numerical-regression
        method:differential)
    endfunction()
    function(tinkerhp_add_parallel_minimize_watersmall_test name precision sequential_dir fixture_name)
      set(_tinkerhp_minimize_features)
      if(precision STREQUAL "MIXED")
        list(APPEND _tinkerhp_minimize_features --feature FPA)
      endif()
      add_test(
        NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
          --profile minimize-convergence
          --executable "$<TARGET_FILE:minimize>"
          --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
          --precision "${precision}"
          ${_tinkerhp_minimize_features}
          --backend GPU
          --mpi-launcher mpirun
          --mpi-ranks 2
          --mpi-layout 1x1x2
          --sequential-report "${sequential_dir}/report.json"
          --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
          --key watersmall_amoebap.key
          --primary-xyz watersmall.xyz
          --output-root "${_tinkerhp_parallel_scientific_output_root}"
          -- watersmall 1.0 -k watersmall_amoebap.key
      )
      set_tests_properties("${name}" PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS 2
        RUN_SERIAL TRUE
        TIMEOUT 300
        FIXTURES_REQUIRED "${fixture_name}"
      )
      tinkerhp_label_test("${name}"
        scope:integration claim:functional claim:numerical-regression
        method:differential)
    endfunction()
    # Cross-layout consistency: one Dynamic run on one process and one on two
    # processes (1x1x2), both from examples/watersmall.dyn, must save the same
    # archive frames within the precision tolerance of the dynamic-layout
    # oracle profile.
    function(tinkerhp_add_dynamic_layout_test case suffix precision)
      set(_tinkerhp_dynamic_layout_features)
      if(precision STREQUAL "MIXED")
        list(APPEND _tinkerhp_dynamic_layout_features --feature FPA)
      endif()
      set(_tinkerhp_dynamic_layout_name
        "tinkerhp-parallel-scientific-dynamic-layout-${case}-${suffix}")
      add_test(
        NAME "${_tinkerhp_dynamic_layout_name}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
          --profile dynamic-layout
          --executable "$<TARGET_FILE:dynamic>"
          --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
          --precision "${precision}"
          ${_tinkerhp_dynamic_layout_features}
          --backend GPU
          --mpi-launcher mpirun
          --mpi-ranks 2
          --mpi-layout 1x1x2
          --expected-decomposition auto
          --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
          --key "watersmall_layout_${case}.key"
          --primary-xyz watersmall.xyz
          --restart watersmall.dyn
          --output-root "${_tinkerhp_parallel_scientific_output_root}"
          -- watersmall ${ARGN} -k "watersmall_layout_${case}"
      )
      set_tests_properties("${_tinkerhp_dynamic_layout_name}" PROPERTIES
        ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
        PROCESSORS 2
        RUN_SERIAL TRUE
        TIMEOUT 300
      )
      tinkerhp_label_test("${_tinkerhp_dynamic_layout_name}"
        scope:integration claim:functional claim:numerical-regression
        method:differential)
    endfunction()
    function(tinkerhp_add_dynamic_layout_tests suffix precision)
      tinkerhp_add_dynamic_layout_test(verlet "${suffix}" "${precision}"
        20 1 0.005 1)
      tinkerhp_add_dynamic_layout_test(baoab "${suffix}" "${precision}"
        20 1 0.005 2 300)
      tinkerhp_add_dynamic_layout_test(berendsen "${suffix}" "${precision}"
        20 1 0.005 4 300 1)
      tinkerhp_add_dynamic_layout_test(montecarlo "${suffix}" "${precision}"
        20 1 0.005 4 300 1)
    endfunction()
    # Optional keywords: PME_RANKS (reciprocal ranks outside the printed grid),
    # ENERGY_THRESHOLD (Dynamic energy threshold override) and
    # DEBUG_ENERGY_REFERENCE/DEBUG_ENERGY_THRESHOLD, which run with TINKER_DEBUG=4
    # (deb_Energy) over the short DEBUG_STEPS trajectory and gate step 1 only.
    function(tinkerhp_add_parallel_scientific_test name ranks precision reference key decomposition)
      cmake_parse_arguments(PARSE_ARGV 6 _tinkerhp_parallel
        "" "PME_RANKS;ENERGY_THRESHOLD;DEBUG_ENERGY_REFERENCE;DEBUG_ENERGY_THRESHOLD;DEBUG_STEPS" "")
      set(_tinkerhp_parallel_scientific_features)
      if(precision STREQUAL "MIXED" AND TINKERHP_ENABLE_FPA)
        list(APPEND _tinkerhp_parallel_scientific_features --feature FPA)
      endif()
      set(_tinkerhp_parallel_pme_arguments)
      if(_tinkerhp_parallel_PME_RANKS)
        list(APPEND _tinkerhp_parallel_pme_arguments --pme-ranks "${_tinkerhp_parallel_PME_RANKS}")
      endif()
      set(_tinkerhp_parallel_threshold_arguments)
      if(_tinkerhp_parallel_ENERGY_THRESHOLD)
        list(APPEND _tinkerhp_parallel_threshold_arguments
          --dynamic-energy-threshold "${_tinkerhp_parallel_ENERGY_THRESHOLD}")
      endif()
      set(_tinkerhp_parallel_debug_arguments)
      if(_tinkerhp_parallel_DEBUG_ENERGY_REFERENCE)
        # Debug-energy dumps perturb the multi-rank trajectory after step 1.
        get_filename_component(_tinkerhp_parallel_key_stem "${key}" NAME_WE)
        list(APPEND _tinkerhp_parallel_debug_arguments
          --energy-horizon 1 --temperature-horizon 1
          --debug-energy-reference "${CMAKE_SOURCE_DIR}/examples/${_tinkerhp_parallel_DEBUG_ENERGY_REFERENCE}"
          --debug-energy-threshold "${_tinkerhp_parallel_DEBUG_ENERGY_THRESHOLD}"
          --
          dhfr2dyn "${_tinkerhp_parallel_DEBUG_STEPS}" 2 20 2 300 -k "${_tinkerhp_parallel_key_stem}")
      endif()
      add_test(
        NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
          --program dynamic
          --executable "$<TARGET_FILE:dynamic>"
          --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
          --precision "${precision}"
          ${_tinkerhp_parallel_scientific_features}
          --backend GPU
          --mpi-launcher mpirun
          --mpi-ranks "${ranks}"
          --mpi-layout "${decomposition}"
          --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
          --key "${key}"
          --reference "${CMAKE_SOURCE_DIR}/examples/${reference}"
          --expected-decomposition "${decomposition}"
          ${_tinkerhp_parallel_pme_arguments}
          ${_tinkerhp_parallel_threshold_arguments}
          --output-root "${_tinkerhp_parallel_scientific_output_root}"
          ${_tinkerhp_parallel_debug_arguments}
      )
      set_tests_properties("${name}" PROPERTIES RUN_SERIAL TRUE TIMEOUT 180)
      if(_tinkerhp_parallel_DEBUG_ENERGY_REFERENCE)
        set_tests_properties("${name}" PROPERTIES
          ENVIRONMENT "TINKER_DEBUG=4;OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader")
      endif()
      set(_tinkerhp_parallel_method method:conformance)
      if(_tinkerhp_parallel_DEBUG_ENERGY_REFERENCE)
        # Debug-energy dumps are compared with a one-rank run of the same case.
        set(_tinkerhp_parallel_method method:conformance method:differential)
      endif()
      tinkerhp_label_test("${name}"
        scope:integration claim:functional claim:numerical-regression
        ${_tinkerhp_parallel_method})
    endfunction()
    if(TINKERHP_PRECISION STREQUAL "DOUBLE")
      tinkerhp_add_parallel_dhfr_analyze_test(
        double DOUBLE dhfr_analyze_double_sequential)
      tinkerhp_add_parallel_minimize_watersmall_test(
        tinkerhp-parallel-scientific-minimize-watersmall-double DOUBLE
        "${CMAKE_BINARY_DIR}/scientific-test-contract/watersmall-minimize-double-sequential"
        watersmall_minimize_double_sequential)
      tinkerhp_add_dynamic_layout_tests(double DOUBLE)
      tinkerhp_add_pimd_layout_test(
        tinkerhp-parallel-scientific-pimd-double-layout-energy DOUBLE
        watersmall.double.2b.pimd.ref "${_tinkerhp_parallel_scientific_output_root}")
    endif()
    if(TINKERHP_PRECISION STREQUAL "MIXED")
      if(TINKERHP_ENABLE_FPA)
        tinkerhp_add_parallel_dhfr_analyze_test(
          fpa MIXED dhfr_analyze_fpa_sequential)
        tinkerhp_add_parallel_minimize_watersmall_test(
          tinkerhp-parallel-scientific-minimize-watersmall-fpa MIXED
          "${CMAKE_BINARY_DIR}/scientific-test-contract/watersmall-minimize-fpa-sequential"
          watersmall_minimize_fpa_sequential)
        tinkerhp_add_dynamic_layout_tests(fpa MIXED)
      endif()
      if(TINKERHP_ENABLE_FPA AND TINKERHP_ENABLE_COLVARS)
        tinkerhp_add_pimd_layout_test(
          tinkerhp-parallel-scientific-pimd-fpa-colvars-layout-energy MIXED
          watersmall.fpa.2b.pimd.ref "${_tinkerhp_parallel_scientific_output_root}"
          --feature FPA --feature COLVARS)
      endif()
      tinkerhp_add_pimd_restart_test(
        tinkerhp-parallel-functional-pimd-restart-complete-4 4 MIXED complete
        "${_tinkerhp_parallel_scientific_output_root}")
      tinkerhp_add_pimd_restart_test(
        tinkerhp-parallel-functional-pimd-restart-resumed-4 4 MIXED resumed
        "${_tinkerhp_parallel_scientific_output_root}")
      tinkerhp_add_pimd_restart_test(
        tinkerhp-parallel-functional-pimd-restart-missing-4 4 MIXED missing
        "${_tinkerhp_parallel_scientific_output_root}")
      tinkerhp_add_pimd_restart_test(
        tinkerhp-parallel-functional-pimd-restart-malformed-4 4 MIXED malformed
        "${_tinkerhp_parallel_scientific_output_root}")
      tinkerhp_add_pimd_watersmall_scientific_test(
        tinkerhp-parallel-scientific-pimd-watersmall-4 4 MIXED
        "${_tinkerhp_parallel_scientific_output_root}" 300)
      tinkerhp_add_pimd_piqtb_functional_test(
        tinkerhp-parallel-functional-pimd-piqtb-watersmall-4
        "${_tinkerhp_parallel_scientific_output_root}")
      if(TINKERHP_ENABLE_FPA)
        add_test(
          NAME tinkerhp-parallel-scientific-dynamic-bench6-fpa-2
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/runtime_refactor_oracle.py" run
            --profile dynamic
            --executable "$<TARGET_FILE:dynamic>"
            --build-report "${CMAKE_BINARY_DIR}/tinkerhp-build-report.txt"
            --precision MIXED
            --backend GPU
            --mpi-launcher mpirun
            --mpi-ranks 2
            --mpi-layout auto
            --feature FPA
            --dynamic-energy-threshold 1e-4
            --dynamic-parallel-initial-threshold 8.1e-7
            --dynamic-parallel-tail-threshold 4.3e-6
            --dynamic-energy-acceptance-ratio 0.43
            --dynamic-parallel-start-threshold 5e-8
            --fixture-dir "${CMAKE_SOURCE_DIR}/examples"
            --key bench6_r.key
            --primary-xyz bench6.xyz
            --restart bench6.dyn
            --restart-reference "${CMAKE_SOURCE_DIR}/examples/bench6.dyn"
            --format-reference "${CMAKE_SOURCE_DIR}/examples/bench6.dyn"
            --reference "${CMAKE_SOURCE_DIR}/examples/bench6_r.fpa.dyn.ref"
            --expected-decomposition auto
            --dynamic-temperature-target 300
            --output-root "${_tinkerhp_parallel_scientific_output_root}"
            -- bench6 50 2 20 2 300 -k bench6_r
        )
        tinkerhp_label_test(tinkerhp-parallel-scientific-dynamic-bench6-fpa-2 scope:integration claim:functional claim:numerical-regression method:conformance)
        set_tests_properties(tinkerhp-parallel-scientific-dynamic-bench6-fpa-2
          PROPERTIES RUN_SERIAL TRUE TIMEOUT 180)
      endif()
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-mixed-auto-2 2 MIXED
        dhfr2dyn_r.dyn.ref dhfr2dyn_r.key auto)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-mixed-1d-4 4 MIXED
        dhfr2dyn_r.dyn.ref dhfr2dyn_r_1d.key explicit-1d)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-mixed-pme1-2 2 MIXED
        dhfr2dyn_r.dyn.ref dhfr2dyn_r_pme1.key auto PME_RANKS 1)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-mixed-pme2-3 3 MIXED
        dhfr2dyn_r.dyn.ref dhfr2dyn_r_pme2.key auto PME_RANKS 2)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-mixed-pme1-3 3 MIXED
        dhfr2dyn_r.dyn.ref dhfr2dyn_r_pme1.key auto PME_RANKS 1)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-mixed-pme1-debug-energy-3 3 MIXED
        dhfr2dyn_r.dyn.ref dhfr2dyn_r_pme1.key auto PME_RANKS 1
        DEBUG_ENERGY_REFERENCE dhfr2dyn_r.fpa.debug-energy.ref
        DEBUG_ENERGY_THRESHOLD 1e-6 DEBUG_STEPS 5)
    elseif(TINKERHP_PRECISION STREQUAL "DOUBLE")
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-auto-4 4 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r.key auto)
      # Automatic 3D layout of three ranks (3x1x1), strict thresholds: guards the
      # block-pair wrap check of the list filter (first-step ev was off by 4.3e-9 relative)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-auto-3 3 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r.key auto)
      # Three reciprocal slabs of 21, 21 and 22 planes (uneven), strict threshold
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-1d-3 3 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r_1d.key explicit-1d)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-pme1-2 2 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r_pme1.key auto PME_RANKS 1)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-pme2-3 3 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r_pme2.key auto PME_RANKS 2)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-pme1-3 3 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r_pme1.key auto PME_RANKS 1)
      tinkerhp_add_parallel_scientific_test(
        tinkerhp-parallel-scientific-dynamic-double-pme1-debug-energy-3 3 DOUBLE
        dhfr2dyn_r.double.dyn.ref dhfr2dyn_r_pme1.key auto PME_RANKS 1
        DEBUG_ENERGY_REFERENCE dhfr2dyn_r.double.debug-energy.ref
        DEBUG_ENERGY_THRESHOLD 1e-9 DEBUG_STEPS 5)
    endif()
  endif()
  add_test(
    NAME tinkerhp-acceptance
    COMMAND "${CMAKE_COMMAND}"
      "-Ddynamic=$<TARGET_FILE:dynamic>"
      "-Dsource_dir=${CMAKE_SOURCE_DIR}"
      "-Droot_dir=${CMAKE_BINARY_DIR}/acceptance-test"
      -P "${CMAKE_SOURCE_DIR}/tests/run_acceptance.cmake"
  )
  tinkerhp_label_test(tinkerhp-acceptance scope:integration claim:functional method:conformance)
  set_tests_properties(tinkerhp-acceptance PROPERTIES
    ENVIRONMENT "OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader"
    RUN_SERIAL TRUE
    TIMEOUT 300
  )
endif()
