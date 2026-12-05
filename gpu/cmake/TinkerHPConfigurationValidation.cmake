cmake_minimum_required(VERSION 3.31)

if(NOT DEFINED TINKERHP_SOURCE_DIR)
  get_filename_component(TINKERHP_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
else()
  get_filename_component(TINKERHP_SOURCE_DIR "${TINKERHP_SOURCE_DIR}" ABSOLUTE)
endif()
if(NOT DEFINED TINKERHP_VALIDATION_DIR)
  set(TINKERHP_VALIDATION_DIR "${CMAKE_CURRENT_BINARY_DIR}/cmake-configuration-validation")
endif()

# Dimension-prefixed test labels: scope, claim, and method values of the test
# vocabulary in GLOSSARY.md. Labels are read from the generated
# CTestTestfile.cmake of each taxonomy fixture.
set(tinkerhp_scope_values static unit integration system)
set(tinkerhp_claim_values functional numerical-regression scientific-result performance)
set(tinkerhp_method_values conformance differential failure-robustness property metamorphic)
set_property(GLOBAL PROPERTY TINKERHP_TEST_TAXONOMY_CONTENTS "")

# CMake 3 writes the test name of add_test and set_tests_properties as a
# bracket argument, CMake 4 as a quoted string: read CTestTestfile.cmake
# with the names in the bracket form that the checks below expect.
function(tinkerhp_read_ctest_file path output)
  file(READ "${path}" contents)
  string(REGEX REPLACE "(add_test|set_tests_properties)\\(\"([^\"]*)\""
    "\\1([=[\\2]=]" contents "${contents}")
  set(${output} "${contents}" PARENT_SCOPE)
endfunction()

function(tinkerhp_append_taxonomy_contents text)
  get_property(contents GLOBAL PROPERTY TINKERHP_TEST_TAXONOMY_CONTENTS)
  set_property(GLOBAL PROPERTY TINKERHP_TEST_TAXONOMY_CONTENTS "${contents}\n${text}")
endfunction()

function(tinkerhp_read_test_labels contents name output)
  set(${output} "" PARENT_SCOPE)
  set(marker "set_tests_properties([=[${name}]=] PROPERTIES")
  string(FIND "${contents}" "${marker}" marker_index)
  if(marker_index EQUAL -1)
    return()
  endif()
  string(SUBSTRING "${contents}" ${marker_index} -1 record_tail)
  string(FIND "${record_tail}" "\n" line_end)
  string(SUBSTRING "${record_tail}" 0 ${line_end} record)
  string(REGEX MATCH "LABELS \"[^\"]*\"" labels_field "${record}")
  if(labels_field STREQUAL "")
    return()
  endif()
  string(REGEX REPLACE "LABELS \"([^\"]*)\"" "\\1" labels "${labels_field}")
  set(${output} "${labels}" PARENT_SCOPE)
endfunction()

function(tinkerhp_assert_test_dimensions name labels)
  if(labels STREQUAL "")
    message(FATAL_ERROR "${name} has no labels")
  endif()
  foreach(dimension scope claim method)
    set(values "${tinkerhp_${dimension}_values}")
    set(found FALSE)
    foreach(label IN LISTS labels)
      if(label MATCHES "^${dimension}:(.*)$")
        set(found TRUE)
        if(NOT CMAKE_MATCH_1 IN_LIST values)
          message(FATAL_ERROR "${name} has non-canonical label ${label}")
        endif()
      endif()
    endforeach()
    if(NOT found)
      message(FATAL_ERROR "${name} is missing a ${dimension}: label")
    endif()
  endforeach()
endfunction()

# Content of every file PLUMED's configure writes, as it is in plumed2/
# (the same list as in TinkerHPPlumed.cmake).
function(tinkerhp_plumed_configure_outputs out)
  set(state "")
  foreach(name IN ITEMS Makefile.conf sourceme.sh config.status config.log stamp-h configure-args)
    set(hash missing)
    if(EXISTS "${TINKERHP_SOURCE_DIR}/plumed2/${name}")
      file(SHA256 "${TINKERHP_SOURCE_DIR}/plumed2/${name}" hash)
    endif()
    list(APPEND state "${name}=${hash}")
  endforeach()
  set(${out} "${state}" PARENT_SCOPE)
endfunction()

function(tinkerhp_assert_test_taxonomy name precision fpa colvars nn)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  tinkerhp_plumed_configure_outputs(plumed_outputs_before)
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_COLVARS=${colvars}
      -DTINKERHP_ENABLE_NN=${nn}
      -DTINKERHP_ENABLE_PLUMED=ON
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=ON
      -DTINKERHP_ENABLE_PERFORMANCE_TESTS=ON
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} taxonomy configuration failed")
  endif()

  # PLUMED is configured in a copy in the build tree; plumed2/ keeps no trace.
  if(NOT EXISTS "${build_dir}/plumed2/config.status")
    message(FATAL_ERROR "${name} did not configure PLUMED in its build tree")
  endif()
  tinkerhp_plumed_configure_outputs(plumed_outputs_after)
  if(NOT plumed_outputs_after STREQUAL plumed_outputs_before)
    message(FATAL_ERROR "${name} PLUMED configure wrote into plumed2/")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL "add_test\\(\\[=\\[[A-Za-z0-9_.-]+\\]=\\]" registrations "${tests}")
  list(LENGTH registrations registration_count)
  if(registration_count EQUAL 0)
    message(FATAL_ERROR "${name} registered no CTests")
  endif()
  foreach(registration IN LISTS registrations)
    string(REGEX REPLACE "add_test\\(\\[=\\[(.*)\\]=\\]" "\\1" test_name "${registration}")
    tinkerhp_read_test_labels("${tests}" "${test_name}" labels)
    tinkerhp_assert_test_dimensions("${test_name}" "${labels}")
  endforeach()
  tinkerhp_append_taxonomy_contents("${tests}")
endfunction()

function(tinkerhp_assert_representative_test_labels name expected)
  get_property(contents GLOBAL PROPERTY TINKERHP_TEST_TAXONOMY_CONTENTS)
  tinkerhp_read_test_labels("${contents}" "${name}" labels)
  if(labels STREQUAL "")
    message(FATAL_ERROR "${name} is not registered in any taxonomy fixture")
  endif()
  tinkerhp_assert_test_dimensions("${name}" "${labels}")
  list(SORT labels)
  set(expected_labels "${expected}")
  list(SORT expected_labels)
  if(NOT labels STREQUAL expected_labels)
    message(FATAL_ERROR "${name} labels are [${labels}]; expected [${expected_labels}]")
  endif()
endfunction()

# Checks the shared-core target graph in a configure-only build.ninja.
function(tinkerhp_assert_shared_core_graph name build_dir colvars)
  file(READ "${build_dir}/compile_commands.json" commands)
  file(READ "${build_dir}/build.ninja" ninja)
  string(FIND "${ninja}" "TARGET_FILE = lib/libtinkerhp_core${CMAKE_SHARED_LIBRARY_SUFFIX}" shared_core_index)
  if(shared_core_index EQUAL -1)
    message(FATAL_ERROR "${name} does not build tinkerhp_core as a shared library")
  endif()
  string(FIND "${ninja}" "Fortran_SHARED_LIBRARY_LINKER__tinkerhp_core" shared_linker_index)
  if(shared_linker_index EQUAL -1)
    message(FATAL_ERROR "${name} does not link the shared core with the Fortran MPI driver")
  endif()
  string(FIND "${ninja}" "-acc" shared_acc_index)
  string(FIND "${ninja}" "-cuda" shared_cuda_index)
  if(shared_acc_index EQUAL -1 OR shared_cuda_index EQUAL -1)
    message(FATAL_ERROR "${name} does not apply the GPU link flags to the shared core")
  endif()
  string(FIND "${commands}" "-fPIC" pic_index)
  if(pic_index EQUAL -1)
    message(FATAL_ERROR "${name} does not compile shared-core objects as PIC")
  endif()
  set(pic_targets
    tinkerhp_modules
    tinkerhp_fortran_common
    tinkerhp_fortran_gpu
    tinkerhp_cuda_fortran
    tinkerhp_cxx
    tinkerhp_2decomp_fft)
  if(colvars)
    list(APPEND pic_targets tinkerhp_colvars)
  endif()
  foreach(target IN LISTS pic_targets)
    string(FIND "${ninja}" "target ${target}\n" target_index)
    if(target_index EQUAL -1)
      message(FATAL_ERROR "${name} is missing the ${target} build rules")
    endif()
    string(SUBSTRING "${ninja}" ${target_index} 5000 target_rules)
    string(FIND "${target_rules}" "-fPIC" target_pic_index)
    if(target_pic_index EQUAL -1)
      message(FATAL_ERROR "${name} does not compile ${target} as PIC")
    endif()
  endforeach()
  file(READ "${build_dir}/cmake_install.cmake" install_script)
  string(FIND "${install_script}" "tinkerhp_core${CMAKE_SHARED_LIBRARY_SUFFIX}" shared_install_index)
  if(shared_install_index EQUAL -1)
    message(FATAL_ERROR "${name} does not install the shared core")
  endif()
  string(FIND "${ninja}" "ORIGIN/../${CMAKE_INSTALL_LIBDIR}" rpath_index)
  if(rpath_index EQUAL -1)
    message(FATAL_ERROR "${name} does not link executables with a relative shared-core RPATH")
  endif()
endfunction()

function(tinkerhp_validate_configuration name precision link_mode fpa ortho colvars nvtx no_mutation suffix required_pattern forbidden_pattern)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_LINK_MODE=${link_mode}
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_ORTHO_BOX_ONLY=${ortho}
      -DTINKERHP_ENABLE_COLVARS=${colvars}
      -DTINKERHP_ENABLE_NVTX=${nvtx}
      -DTINKERHP_ENABLE_NO_MUTATION=${no_mutation}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} configuration failed")
  endif()

  file(READ "${build_dir}/tinkerhp-build-report.txt" report)
  string(FIND "${report}" "Link mode: ${link_mode}" link_mode_index)
  if(link_mode_index EQUAL -1)
    message(FATAL_ERROR "${name} did not report link mode ${link_mode}")
  endif()
  string(FIND "${report}" "Binary suffix: ${suffix}" suffix_index)
  if(suffix_index EQUAL -1)
    message(FATAL_ERROR "${name} did not report suffix ${suffix}")
  endif()

  file(READ "${build_dir}/compile_commands.json" commands)
  if(NOT required_pattern STREQUAL "")
    string(FIND "${commands}" "${required_pattern}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} is missing ${required_pattern}")
    endif()
  endif()
  if(NOT forbidden_pattern STREQUAL "")
    string(FIND "${commands}" "${forbidden_pattern}" forbidden_index)
    if(NOT forbidden_index EQUAL -1)
      message(FATAL_ERROR "${name} unexpectedly contains ${forbidden_pattern}")
    endif()
  endif()

  if(link_mode STREQUAL "SHARED")
    tinkerhp_assert_shared_core_graph("${name}" "${build_dir}" "${colvars}")
  endif()
endfunction()

function(tinkerhp_assert_acceptance_registration name link_mode precision fpa colvars architecture binary_suffix)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_LINK_MODE=${link_mode}
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_COLVARS=${colvars}
      -DTINKERHP_GPU_ARCHITECTURES=${architecture}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} acceptance-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  foreach(expected
      "-Ddynamic=${build_dir}/bin/dynamic${binary_suffix}"
      "-Droot_dir=${build_dir}/acceptance-test"
      "tests/run_acceptance.cmake")
    string(FIND "${tests}" "${expected}" expected_index)
    if(expected_index EQUAL -1)
      message(FATAL_ERROR "${name} acceptance test is missing ${expected}")
    endif()
  endforeach()
  string(REGEX MATCH "add_test\\(\\[=\\[tinkerhp-acceptance\\]=\\][^\n]*\n[^\n]*" acceptance_block "${tests}")
  if(acceptance_block STREQUAL "")
    message(FATAL_ERROR "${name} acceptance test registration was not found")
  endif()
  string(FIND "${acceptance_block}" "WORKING_DIRECTORY" working_directory_index)
  if(NOT working_directory_index EQUAL -1)
    message(FATAL_ERROR "${name} acceptance test sets a working directory")
  endif()
  foreach(expected "OMPI_MCA_btl=self,vader" "RUN_SERIAL" "-Dsource_dir=${TINKERHP_SOURCE_DIR}")
    string(FIND "${acceptance_block}" "${expected}" expected_index)
    if(expected_index EQUAL -1)
      message(FATAL_ERROR "${name} acceptance test is missing ${expected}")
    endif()
  endforeach()
  tinkerhp_read_test_labels("${tests}" tinkerhp-acceptance acceptance_labels)
  tinkerhp_assert_test_dimensions(tinkerhp-acceptance "${acceptance_labels}")
  tinkerhp_append_taxonomy_contents("${tests}")
endfunction()

function(tinkerhp_assert_parallel_scientific_registration name precision)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${TINKERHP_ENABLE_FPA}
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=ON
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} parallel scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  if(precision STREQUAL "DOUBLE")
    set(expected_tests
      "tinkerhp-parallel-scientific-dynamic-double-auto-4"
      "--precision\" \"DOUBLE\""
      "--mpi-ranks\" \"4\""
      "dhfr2dyn_r.double.dyn.ref"
      "dhfr2dyn_r.key"
      "tinkerhp-parallel-scientific-dynamic-double-auto-3"
      "tinkerhp-parallel-scientific-dynamic-double-1d-3"
      "dhfr2dyn_r_1d.key"
      "tinkerhp-parallel-scientific-dynamic-double-pme1-2"
      "tinkerhp-parallel-scientific-dynamic-double-pme2-3"
      "dhfr2dyn_r_pme2.key"
      "tinkerhp-parallel-scientific-dynamic-double-pme1-3"
      "dhfr2dyn_r_pme1.key"
      "--mpi-ranks\" \"3\""
      "--pme-ranks\" \"1\""
      "tinkerhp-parallel-scientific-dynamic-double-pme1-debug-energy-3"
      "dhfr2dyn_r.double.debug-energy.ref"
      "--debug-energy-threshold\" \"1e-9\""
      "TINKER_DEBUG=4")
    set(forbidden_test "tinkerhp-parallel-scientific-dynamic-mixed")
  else()
    set(expected_tests
      "tinkerhp-parallel-scientific-dynamic-mixed-auto-2"
      "tinkerhp-parallel-scientific-dynamic-mixed-1d-4"
      "--mpi-ranks\" \"2\""
      "--mpi-ranks\" \"4\""
      "dhfr2dyn_r_1d.key"
      "tinkerhp-parallel-scientific-dynamic-mixed-pme1-2"
      "tinkerhp-parallel-scientific-dynamic-mixed-pme2-3"
      "dhfr2dyn_r_pme2.key"
      "tinkerhp-parallel-scientific-dynamic-mixed-pme1-3"
      "tinkerhp-parallel-scientific-dynamic-mixed-pme1-debug-energy-3"
      "dhfr2dyn_r.fpa.debug-energy.ref"
      "--debug-energy-threshold\" \"1e-6\""
      "dhfr2dyn_r_pme1.key"
      "--mpi-ranks\" \"3\""
      "--pme-ranks\" \"1\""
      "TINKER_DEBUG=4")
    set(forbidden_test "tinkerhp-parallel-scientific-dynamic-double")
  endif()
  list(APPEND expected_tests
    "\"mpirun\" \"-n\""
    "RUN_SERIAL \"TRUE\" TIMEOUT \"180\""
    "parallel-scientific-test-contract")
  foreach(expected IN LISTS expected_tests)
    string(FIND "${tests}" "${expected}" expected_index)
    if(expected_index EQUAL -1)
      message(FATAL_ERROR "${name} parallel scientific test is missing ${expected}")
    endif()
  endforeach()
  string(REGEX MATCH
    "add_test\\(\\[=\\[tinkerhp-parallel-scientific-dynamic-[a-z]+-pme1-2\\]=\\][^\n]*--mpi-ranks\\\" \\\"2\\\"[^\n]*--pme-ranks\\\" \\\"1\\\""
    pme1_two_rank_registration "${tests}")
  if(pme1_two_rank_registration STREQUAL "")
    message(FATAL_ERROR "${name} pme1-2 test is not a two-rank run with one PME rank")
  endif()
  if(precision STREQUAL "DOUBLE")
    string(REGEX MATCH
      "add_test\\(\\[=\\[tinkerhp-parallel-scientific-dynamic-double-auto-3\\]=\\][^\n]*--mpi-ranks\\\" \\\"3\\\"[^\n]*dhfr2dyn_r.key"
      auto3_registration "${tests}")
    if(auto3_registration STREQUAL "")
      message(FATAL_ERROR "${name} double-auto-3 test is not a three-rank dhfr2dyn_r.key run")
    endif()
    string(REGEX MATCH
      "add_test\\(\\[=\\[tinkerhp-parallel-scientific-dynamic-double-pme2-3\\]=\\][^\n]*--pme-ranks\\\" \\\"2\\\"[^\n]*"
      pme2_double_registration "${tests}")
    if(pme2_double_registration STREQUAL "")
      message(FATAL_ERROR "${name} double-pme2-3 test lacks its PME rank count")
    endif()
    string(FIND "${pme2_double_registration}" "--dynamic-energy-threshold" pme2_threshold_index)
    if(NOT pme2_threshold_index EQUAL -1)
      message(FATAL_ERROR "${name} double-pme2-3 test overrides the DOUBLE energy threshold")
    endif()
  endif()
  string(FIND "${tests}" "${forbidden_test}" forbidden_index)
  if(NOT forbidden_index EQUAL -1)
    message(FATAL_ERROR "${name} registered a parallel scientific test for another precision")
  endif()
  if(precision STREQUAL "MIXED")
    foreach(mixed_test
        tinkerhp-parallel-scientific-dynamic-mixed-auto-2
        tinkerhp-parallel-scientific-dynamic-mixed-1d-4
        tinkerhp-parallel-scientific-dynamic-mixed-pme1-2
        tinkerhp-parallel-scientific-dynamic-mixed-pme2-3
        tinkerhp-parallel-scientific-dynamic-mixed-pme1-3
        tinkerhp-parallel-scientific-dynamic-mixed-pme1-debug-energy-3)
      string(REGEX MATCH
        "add_test\\(\\[=\\[${mixed_test}\\]=\\][^\\n]*--feature\\\" \\\"FPA\\\""
        fpa_registration "${tests}")
      if(TINKERHP_ENABLE_FPA AND fpa_registration STREQUAL "")
        message(FATAL_ERROR "${name} ${mixed_test} omits its FPA oracle feature")
      elseif(NOT TINKERHP_ENABLE_FPA AND NOT fpa_registration STREQUAL "")
        message(FATAL_ERROR "${name} ${mixed_test} declares FPA while FPA is disabled")
      endif()
    endforeach()
  endif()
endfunction()

function(tinkerhp_assert_bench6_scientific_registration name precision fpa expected reference)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${fpa}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} Bench6 scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp-scientific-dynamic-bench6-[a-z]+\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(expected STREQUAL "")
    if(NOT registration_count EQUAL 0)
      message(FATAL_ERROR "${name} unexpectedly registered a Bench6 scientific test")
    endif()
    return()
  endif()
  string(FIND "${registered}" "${expected}" expected_index)
  if(NOT registration_count EQUAL 1 OR expected_index EQUAL -1)
    message(FATAL_ERROR "${name} did not register only ${expected}")
  endif()
  foreach(required
      "--precision\" \"${precision}\""
      "--mpi-ranks\" \"1\""
      "bench6_r.key"
      "bench6.xyz"
      "bench6.dyn"
      "${reference}"
      "bench6\" \"50\" \"2\" \"20\" \"2\" \"300\" \"-k\" \"bench6_r")
    string(FIND "${tests}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} Bench6 scientific test is missing ${required}")
    endif()
  endforeach()
  if(fpa STREQUAL "ON")
    string(FIND "${tests}" "--feature\" \"FPA\"" feature_index)
    if(feature_index EQUAL -1)
      message(FATAL_ERROR "${name} Bench6 FPA test is missing FPA build evidence")
    endif()
    string(FIND "${tests}" "--dynamic-energy-threshold\" \"1e-4\"" threshold_index)
    if(threshold_index EQUAL -1)
      message(FATAL_ERROR "${name} Bench6 FPA test is missing its declared threshold")
    endif()
  endif()
endfunction()

function(tinkerhp_assert_dhfr_b_scientific_registration name precision expected reference)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} DHFR-B scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  if(expected STREQUAL "")
    string(REGEX MATCHALL
      "add_test\\(\\[=\\[tinkerhp-scientific-dynamic-dhfr-b-double\\]=\\]"
      registered "${tests}")
    list(LENGTH registered registration_count)
    if(NOT registration_count EQUAL 0)
      message(FATAL_ERROR "${name} unexpectedly registered a DHFR-B scientific test")
    endif()
    return()
  endif()

  string(REGEX MATCHALL
    "add_test\\(\\[=\\[${expected}\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(NOT registration_count EQUAL 1)
    message(FATAL_ERROR "${name} did not register exactly one DHFR-B scientific test")
  endif()

  set(test_marker "add_test([=[${expected}]=]")
  string(FIND "${tests}" "${test_marker}" test_start)
  string(SUBSTRING "${tests}" ${test_start} -1 test_tail)
  string(FIND "${test_tail}" "\n" test_line_length)
  string(SUBSTRING "${test_tail}" 0 ${test_line_length} test_record)
  foreach(required
      "--profile\" \"dynamic\""
      "--precision\" \"${precision}\""
      "--mpi-launcher\" \"mpirun\""
      "--mpi-ranks\" \"1\""
      "dhfr2dyn_B.key"
      "dhfr2dyn.xyz"
      "dhfr2dyn.dyn"
      "${reference}"
      "dhfr2dyn\" \"25\" \"10\" \"200\" \"4\" \"300\" \"1.0\" \"-k\" \"dhfr2dyn_B")
    string(FIND "${test_record}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} DHFR-B scientific test is missing ${required}")
    endif()
  endforeach()

  file(READ "${TINKERHP_SOURCE_DIR}/examples/dhfr2dyn_B.key" key_contents)
  string(TOLOWER "${key_contents}" lower_key_contents)
  string(REGEX MATCH "(^|[\\n\\r])[ \\t]*run-mode[ \\t]+" forced_mode
    "${lower_key_contents}")
  if(NOT forced_mode STREQUAL "")
    message(FATAL_ERROR "${name} DHFR-B fixture still forces a run mode")
  endif()
endfunction()

function(tinkerhp_assert_performance_registration name precision fpa enabled expected)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_PERFORMANCE_TESTS=${enabled}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} performance-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp-performance-dynamic-dhfr-b-fpa\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(expected STREQUAL "")
    if(NOT registration_count EQUAL 0)
      message(FATAL_ERROR "${name} unexpectedly registered a performance test")
    endif()
    return()
  endif()
  if(NOT registration_count EQUAL 1)
    message(FATAL_ERROR "${name} did not register exactly one performance test")
  endif()
  set(test_marker "add_test([=[tinkerhp-performance-dynamic-dhfr-b-fpa]=]")
  set(properties_marker
    "set_tests_properties([=[tinkerhp-performance-dynamic-dhfr-b-fpa]=]")
  string(FIND "${tests}" "${test_marker}" test_start)
  string(FIND "${tests}" "${properties_marker}" properties_start)
  if(test_start EQUAL -1 OR properties_start EQUAL -1)
    message(FATAL_ERROR "${name} performance test registration is incomplete")
  endif()
  string(SUBSTRING "${tests}" ${test_start} -1 test_tail)
  string(FIND "${test_tail}" "\n" test_line_length)
  string(SUBSTRING "${test_tail}" 0 ${test_line_length} test_record)
  string(SUBSTRING "${tests}" ${properties_start} -1 properties_tail)
  string(FIND "${properties_tail}" "\n" properties_line_length)
  string(SUBSTRING "${properties_tail}" 0 ${properties_line_length} properties_record)
  set(registration "${test_record}\n${properties_record}")
  foreach(required
      "--profile" "dynamic-performance"
      "--precision" "MIXED"
      "--mpi-ranks" "1"
      "--feature" "FPA"
      "dhfr2dyn_B_perf.key"
      "dhfr2dyn_B_perf.fpa.dyn.ref"
      "5000" "-k" "dhfr2dyn_B_perf"
      "LABELS" "performance"
      "RUN_SERIAL" "TRUE" "TIMEOUT" "900")
    string(FIND "${registration}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} performance test is missing ${required}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_watersmall_scientific_registration name precision expected reference)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} Watersmall AMOEBA+ scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[${expected}\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(expected STREQUAL "")
    if(NOT registration_count EQUAL 0)
      message(FATAL_ERROR "${name} unexpectedly registered a Watersmall AMOEBA+ scientific test")
    endif()
    return()
  endif()
  if(NOT registration_count EQUAL 1)
    message(FATAL_ERROR "${name} did not register only ${expected}")
  endif()
  foreach(required
      "--precision\" \"${precision}\""
      "--mpi-launcher\" \"mpirun\""
      "--mpi-ranks\" \"1\""
      "watersmall_amoebap.key"
      "watersmall.xyz"
      "watersmall.dyn"
      "${reference}"
      "--energy-horizon\" \"50\""
      "--temperature-horizon\" \"20\""
      "watersmall\" \"50\" \"2\" \"200\" \"2\" \"300\" \"-k\" \"watersmall_amoebap.key")
    string(FIND "${tests}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} Watersmall AMOEBA+ scientific test is missing ${required}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_pimd_watersmall_scientific_registration
    name precision fpa parallel expected target_temperature)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=${parallel}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} Watersmall PIMD scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp(-parallel)?-scientific-pimd-watersmall-[a-z0-9-]+\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(NOT registration_count EQUAL ${expected})
    message(FATAL_ERROR "${name} registered ${registration_count} Watersmall PIMD scientific tests; expected ${expected}")
  endif()
  if(expected EQUAL 0)
    return()
  endif()
  string(TOLOWER "${precision}" precision_lower)
  set(expected_tests "tinkerhp-scientific-pimd-watersmall-${precision_lower}")
  if(expected EQUAL 2)
    list(APPEND expected_tests "tinkerhp-parallel-scientific-pimd-watersmall-4")
  endif()
  foreach(test_name IN LISTS expected_tests)
    string(FIND "${tests}" "add_test([=[${test_name}]=]" test_start)
    string(FIND "${tests}" "set_tests_properties([=[${test_name}]=]" properties_start)
    if(test_start EQUAL -1 OR properties_start EQUAL -1)
      message(FATAL_ERROR "${name} is missing the ${test_name} registration or properties")
    endif()
    string(SUBSTRING "${tests}" ${test_start} -1 test_tail)
    string(FIND "${test_tail}" "\n" test_line_length)
    string(SUBSTRING "${test_tail}" 0 ${test_line_length} test_record)
    string(SUBSTRING "${tests}" ${properties_start} -1 properties_tail)
    string(FIND "${properties_tail}" "\n" properties_line_length)
    string(SUBSTRING "${properties_tail}" 0 ${properties_line_length} properties_record)
    if(test_name MATCHES "^tinkerhp-parallel-")
      set(expected_ranks 4)
    else()
      set(expected_ranks 1)
    endif()
    foreach(required
        "--profile\" \"pimd\""
        "--precision\" \"${precision}\""
        "--mpi-launcher\" \"mpirun\""
        "--mpi-ranks\" \"${expected_ranks}\""
        "watersmall.key"
        "watersmall.xyz"
        "watersmall.double.pimd.ref"
        "watersmall\" \"1000\" \"2\" \"20\" \"2\" \"300"
        "--centroid-temperature-target\" \"${target_temperature}")
      string(FIND "${test_record}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} ${test_name} is missing ${required}")
      endif()
    endforeach()
    foreach(required "PROCESSORS \"${expected_ranks}\"" "RUN_SERIAL \"TRUE\"" "TIMEOUT \"120\"")
      string(FIND "${properties_record}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} ${test_name} is missing ${required}")
      endif()
    endforeach()
    if(fpa STREQUAL "ON" AND precision STREQUAL "MIXED")
      string(FIND "${test_record}" "--feature\" \"FPA\"" feature_index)
      if(feature_index EQUAL -1)
        message(FATAL_ERROR "${name} ${test_name} is missing FPA build evidence")
      endif()
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_pimd_double_layout_registration name precision parallel expected)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=${parallel}
    RESULT_VARIABLE configure_result
    OUTPUT_QUIET
    ERROR_QUIET)
  if(NOT configure_result EQUAL 0)
    message(FATAL_ERROR "${name} PIMD DOUBLE-layout configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp-parallel-scientific-pimd-double-layout-energy\\]=\\]"
    registrations "${tests}")
  list(LENGTH registrations registration_count)
  if(expected)
    if(NOT precision STREQUAL "DOUBLE" OR NOT registration_count EQUAL 1)
      message(FATAL_ERROR "${name} did not register exactly one DOUBLE paired-layout PIMD test")
    endif()
    set(test_name "tinkerhp-parallel-scientific-pimd-double-layout-energy")
    string(FIND "${tests}" "add_test([=[${test_name}]=]" test_start)
    string(FIND "${tests}" "set_tests_properties([=[${test_name}]=]" properties_start)
    if(test_start EQUAL -1 OR properties_start EQUAL -1)
      message(FATAL_ERROR "${name} is missing the paired-layout PIMD registration or properties")
    endif()
    string(SUBSTRING "${tests}" ${test_start} -1 test_tail)
    string(FIND "${test_tail}" "\n" test_line_length)
    string(SUBSTRING "${test_tail}" 0 ${test_line_length} test_record)
    string(SUBSTRING "${tests}" ${properties_start} -1 properties_tail)
    string(FIND "${properties_tail}" "\n" properties_line_length)
    string(SUBSTRING "${properties_tail}" 0 ${properties_line_length} properties_record)
    foreach(required
        "--profile\" \"pimd-layout\""
        "--precision\" \"DOUBLE\""
        "--mpi-ranks\" \"4\""
        "watersmall_b2.key"
        "watersmall.xyz"
        "watersmall.double.2b.pimd.ref"
        "watersmall\" \"50\" \"2\" \"20\" \"2\" \"300\" \"-k\" \"watersmall_b2")
      string(FIND "${test_record}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} registration is missing ${required}")
      endif()
    endforeach()
    foreach(required "PROCESSORS \"4\"" "RUN_SERIAL \"TRUE\"" "TIMEOUT \"180\"")
      string(FIND "${properties_record}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} registration is missing ${required}")
      endif()
    endforeach()
  elseif(NOT registration_count EQUAL 0)
    message(FATAL_ERROR "${name} unexpectedly registered the paired-layout PIMD test")
  endif()
endfunction()

function(tinkerhp_assert_pimd_fpa_layout_registration name fpa colvars parallel expected)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=MIXED
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_COLVARS=${colvars}
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=${parallel}
    RESULT_VARIABLE configure_result
    OUTPUT_QUIET
    ERROR_QUIET)
  if(NOT configure_result EQUAL 0)
    message(FATAL_ERROR "${name} MIXED/FPA PIMD-layout configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  set(test_name "tinkerhp-parallel-scientific-pimd-fpa-colvars-layout-energy")
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[${test_name}\\]=\\]" registrations "${tests}")
  list(LENGTH registrations registration_count)
  if(expected)
    if(NOT fpa STREQUAL "ON" OR NOT colvars STREQUAL "ON"
        OR NOT parallel STREQUAL "ON" OR NOT registration_count EQUAL 1)
      message(FATAL_ERROR "${name} did not register exactly one FPA/Colvars paired PIMD test")
    endif()
    string(FIND "${tests}" "add_test([=[${test_name}]=]" test_start)
    string(FIND "${tests}" "set_tests_properties([=[${test_name}]=]" properties_start)
    if(test_start EQUAL -1 OR properties_start EQUAL -1)
      message(FATAL_ERROR "${name} is missing the FPA paired PIMD registration or properties")
    endif()
    string(SUBSTRING "${tests}" ${test_start} -1 test_tail)
    string(FIND "${test_tail}" "\n" test_line_length)
    string(SUBSTRING "${test_tail}" 0 ${test_line_length} test_record)
    string(SUBSTRING "${tests}" ${properties_start} -1 properties_tail)
    string(FIND "${properties_tail}" "\n" properties_line_length)
    string(SUBSTRING "${properties_tail}" 0 ${properties_line_length} properties_record)
    foreach(required
        "--profile\" \"pimd-layout\""
        "--precision\" \"MIXED\""
        "--mpi-ranks\" \"4\""
        "--feature\" \"FPA\""
        "--feature\" \"COLVARS\""
        "watersmall.fpa.2b.pimd.ref")
      string(FIND "${test_record}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} registration is missing ${required}")
      endif()
    endforeach()
    foreach(required "PROCESSORS \"4\"" "RUN_SERIAL \"TRUE\"" "TIMEOUT \"180\"")
      string(FIND "${properties_record}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} registration is missing ${required}")
      endif()
    endforeach()
  elseif(NOT registration_count EQUAL 0)
    message(FATAL_ERROR "${name} unexpectedly registered the FPA paired PIMD test")
  endif()
endfunction()

function(tinkerhp_assert_analyze_beads_watersmall_functional_registration name precision fpa expected)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${fpa}
    RESULT_VARIABLE configure_result
    OUTPUT_QUIET
    ERROR_QUIET)
  if(NOT configure_result EQUAL 0)
    message(FATAL_ERROR "${name} Watersmall analyze_beads functional-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp-functional-analyze-beads-watersmall-[a-z0-9-]+\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(NOT registration_count EQUAL ${expected})
    message(FATAL_ERROR "${name} registered ${registration_count} Watersmall analyze_beads functional tests; expected ${expected}")
  endif()
  if(expected EQUAL 0)
    return()
  endif()
  foreach(required
      "--profile\" \"analyze-beads\""
      "--precision\" \"${precision}\""
      "--mpi-launcher\" \"mpirun\""
      "watersmall.key"
      "watersmall.xyz"
      "--bead-archive-source\" \"watersmall.xyz\""
      "--bead-archive-count\" \"32\""
      "watersmall\" \"E\" \"300")
    string(FIND "${tests}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} Watersmall analyze_beads functional test is missing ${required}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_pimd_piqtb_functional_registration)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/pimd-piqtb-parallel")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=MIXED
      -DTINKERHP_ENABLE_FPA=OFF
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=ON
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "PIQTB functional-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  foreach(required
      "tinkerhp-parallel-functional-pimd-piqtb-watersmall-4"
      "--profile\" \"pimd-piqtb\""
      "--mpi-ranks\" \"4\""
      "watersmall_pimd.key"
      "watersmall\" \"1\" \"2\" \"2\" \"2\" \"300\" \"-k\" \"watersmall_pimd")
    string(FIND "${tests}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "PIQTB functional test is missing ${required}")
    endif()
  endforeach()
  string(FIND "${tests}" "--feature\" \"FPA\"" feature_index)
  if(NOT feature_index EQUAL -1)
    message(FATAL_ERROR "PIQTB functional test must not require FPA")
  endif()
endfunction()

function(tinkerhp_assert_iceii_minimize_scientific_registration name precision expected reference)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} IceII Minimize scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp-scientific-minimize-iceii-double\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(expected STREQUAL "")
    if(NOT registration_count EQUAL 0)
      message(FATAL_ERROR "${name} unexpectedly registered an IceII Minimize scientific test")
    endif()
    return()
  endif()
  if(NOT registration_count EQUAL 1)
    message(FATAL_ERROR "${name} did not register exactly one IceII Minimize scientific test")
  endif()
  foreach(required
      "--profile\" \"minimize\""
      "--precision\" \"DOUBLE\""
      "--mpi-launcher\" \"mpirun\""
      "--mpi-ranks\" \"1\""
      "iceII-large-amoeba_b.key"
      "iceII-large-amoeba.xyz"
      "${reference}"
      "iceII-large-amoeba.xyz\" \"1.0\" \"-k\" \"iceII-large-amoeba_b")
    string(FIND "${tests}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${name} IceII Minimize scientific test is missing ${required}")
    endif()
  endforeach()

  file(READ "${TINKERHP_SOURCE_DIR}/examples/iceII-large-amoeba_b.key" key_contents)
  string(TOLOWER "${key_contents}" lower_key_contents)
  string(REGEX MATCH "(^|[\\n\\r])[ \\t]*run-mode[ \\t]+" forced_mode
    "${lower_key_contents}")
  if(NOT forced_mode STREQUAL "")
    message(FATAL_ERROR "${name} IceII fixture still forces a run mode")
  endif()
endfunction()

function(tinkerhp_extract_ctest_line contents command test_name output)
  string(FIND "${contents}" "${command}([=[${test_name}]=]" line_start)
  if(line_start EQUAL -1)
    set("${output}" "" PARENT_SCOPE)
    return()
  endif()
  string(SUBSTRING "${contents}" ${line_start} -1 line)
  string(FIND "${line}" "\n" line_end)
  if(line_end EQUAL -1)
    set("${output}" "${line}" PARENT_SCOPE)
  else()
    string(SUBSTRING "${line}" 0 ${line_end} line)
    set("${output}" "${line}" PARENT_SCOPE)
  endif()
endfunction()

function(tinkerhp_prepare_registration_tests name precision fpa parallel output_tests)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=${precision}
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=${parallel}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} registration-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  foreach(test_name IN LISTS ARGN)
    if(test_name STREQUAL "")
      continue()
    endif()
    string(REGEX MATCHALL
      "add_test\\(\\[=\\[${test_name}\\]=\\]"
      registered "${tests}")
    list(LENGTH registered registration_count)
    if(NOT registration_count EQUAL 1)
      message(FATAL_ERROR "${name} did not register exactly one ${test_name} test")
    endif()
  endforeach()
  set("${output_tests}" "${tests}" PARENT_SCOPE)
endfunction()

function(tinkerhp_assert_watersmall_minimize_registration
    name precision fpa parallel expected_sequential expected_parallel)
  tinkerhp_prepare_registration_tests(
    "${name}" "${precision}" "${fpa}" "${parallel}" tests
    "${expected_sequential}" "${expected_parallel}")

  if(NOT expected_sequential STREQUAL "")
    tinkerhp_extract_ctest_line(
      "${tests}" add_test "${expected_sequential}" sequential_registration)
    foreach(required
        "--profile\" \"minimize-convergence\""
        "--precision\" \"${precision}\""
        "--mpi-ranks\" \"1\""
        "watersmall_amoebap.key"
        "watersmall.xyz"
        "--replace-output-dir"
        "watersmall\" \"1.0\" \"-k\" \"watersmall_amoebap.key")
      string(FIND "${sequential_registration}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR
          "${name} sequential watersmall Minimize test is missing ${required}")
      endif()
    endforeach()
    if(precision STREQUAL "MIXED")
      string(FIND "${sequential_registration}" "--feature\" \"FPA\"" fpa_index)
      if(fpa AND fpa_index EQUAL -1)
        message(FATAL_ERROR "${name} MIXED Minimize test omitted FPA")
      elseif(NOT fpa AND NOT fpa_index EQUAL -1)
        message(FATAL_ERROR "${name} non-FPA Minimize test unexpectedly enables FPA")
      endif()
    endif()
  else()
    string(REGEX MATCHALL
      "add_test\\(\\[=\\[tinkerhp-scientific-minimize-watersmall-(double|fpa)\\]=\\]"
      sequential_tests "${tests}")
    if(sequential_tests)
      message(FATAL_ERROR "${name} unexpectedly registered sequential watersmall Minimize")
    endif()
  endif()

  if(NOT expected_parallel STREQUAL "")
    tinkerhp_extract_ctest_line(
      "${tests}" add_test "${expected_parallel}" parallel_registration)
    foreach(required
        "--profile\" \"minimize-convergence\""
        "--precision\" \"${precision}\""
        "--mpi-ranks\" \"2\""
        "--mpi-layout\" \"1x1x2\""
        "--sequential-report"
        "watersmall_amoebap.key"
        "watersmall.xyz"
        "watersmall\" \"1.0\" \"-k\" \"watersmall_amoebap.key")
      string(FIND "${parallel_registration}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR
          "${name} parallel watersmall Minimize test is missing ${required}")
      endif()
    endforeach()
    if(precision STREQUAL "DOUBLE")
      set(expected_fixture "watersmall_minimize_double_sequential")
    else()
      set(expected_fixture "watersmall_minimize_fpa_sequential")
    endif()
    tinkerhp_extract_ctest_line(
      "${tests}" set_tests_properties "${expected_parallel}" parallel_properties)
    string(FIND "${parallel_properties}" "FIXTURES_REQUIRED \"${expected_fixture}\""
      fixture_index)
    if(fixture_index EQUAL -1)
      message(FATAL_ERROR
        "${name} parallel watersmall Minimize test does not require its sequential fixture")
    endif()
    if(precision STREQUAL "MIXED")
      string(FIND "${parallel_registration}" "--feature\" \"FPA\"" fpa_index)
      if(fpa AND fpa_index EQUAL -1)
        message(FATAL_ERROR "${name} parallel MIXED Minimize test omitted FPA")
      endif()
    endif()
  else()
    string(REGEX MATCHALL
      "add_test\\(\\[=\\[tinkerhp-parallel-scientific-minimize-watersmall-(double|fpa)\\]=\\]"
      parallel_tests "${tests}")
    if(parallel_tests)
      message(FATAL_ERROR "${name} unexpectedly registered parallel watersmall Minimize")
    endif()
  endif()
endfunction()

function(tinkerhp_assert_dhfr_analyze_registration
    name precision fpa parallel expected_sequential expected_parallel)
  tinkerhp_prepare_registration_tests(
    "${name}" "${precision}" "${fpa}" "${parallel}" tests
    "${expected_sequential}" "${expected_parallel}")

  if(expected_sequential STREQUAL "")
    string(REGEX MATCHALL
      "add_test\\(\\[=\\[tinkerhp-scientific-analyze-dhfr-(double|fpa)-sequential\\]=\\]"
      sequential_tests "${tests}")
    if(sequential_tests)
      message(FATAL_ERROR "${name} unexpectedly registered a DHFR Analyze baseline")
    endif()
  else()
    tinkerhp_extract_ctest_line(
      "${tests}" add_test "${expected_sequential}" sequential_registration)
    foreach(required
        "--profile"
        "analyze-baseline"
        "--precision"
        "${precision}"
        "--mpi-ranks"
        "1"
        "--mpi-layout"
        "1x1x1"
        "--output-dir"
        "dhfr2.key"
        "dhfr2.xyz"
        "dhfr2"
        "-k"
        "dhfr2"
        "E")
      string(FIND "${sequential_registration}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} sequential DHFR Analyze test is missing ${required}")
      endif()
    endforeach()
    if(precision STREQUAL "MIXED" AND fpa)
      string(FIND "${sequential_registration}" "--feature" feature_index)
      string(FIND "${sequential_registration}" "FPA" fpa_index)
      if(feature_index EQUAL -1 OR fpa_index EQUAL -1)
        message(FATAL_ERROR "${name} sequential MIXED Analyze test omitted FPA")
      endif()
    endif()
    set(fixture "dhfr_analyze_double_sequential")
    if(precision STREQUAL "MIXED")
      set(fixture "dhfr_analyze_fpa_sequential")
    endif()
    tinkerhp_extract_ctest_line(
      "${tests}" set_tests_properties "${expected_sequential}" sequential_properties)
    string(FIND "${sequential_properties}" "FIXTURES_SETUP" fixture_property_index)
    string(FIND "${sequential_properties}" "${fixture}" fixture_index)
    if(fixture_property_index EQUAL -1 OR fixture_index EQUAL -1)
      message(FATAL_ERROR "${name} sequential DHFR Analyze test is missing its fixture setup")
    endif()
  endif()

  if(expected_parallel STREQUAL "")
    string(REGEX MATCHALL
      "add_test\\(\\[=\\[tinkerhp-parallel-scientific-analyze-dhfr-(double|fpa)\\]=\\]"
      parallel_tests "${tests}")
    if(parallel_tests)
      message(FATAL_ERROR "${name} unexpectedly registered parallel DHFR Analyze")
    endif()
  else()
    tinkerhp_extract_ctest_line(
      "${tests}" add_test "${expected_parallel}" parallel_registration)
    foreach(required
        "--profile"
        "analyze"
        "--precision"
        "${precision}"
        "--mpi-ranks"
        "2"
        "--mpi-layout"
        "1x1x2"
        "--sequential-report"
        "--expected-decomposition"
        "auto"
        "dhfr2.key"
        "dhfr2.xyz"
        "dhfr2"
        "-k"
        "dhfr2"
        "E")
      string(FIND "${parallel_registration}" "${required}" required_index)
      if(required_index EQUAL -1)
        message(FATAL_ERROR "${name} parallel DHFR Analyze test is missing ${required}")
      endif()
    endforeach()
    if(precision STREQUAL "MIXED" AND fpa)
      string(FIND "${parallel_registration}" "--feature" feature_index)
      string(FIND "${parallel_registration}" "FPA" fpa_index)
      if(feature_index EQUAL -1 OR fpa_index EQUAL -1)
        message(FATAL_ERROR "${name} parallel MIXED Analyze test omitted FPA")
      endif()
      set(fixture "dhfr_analyze_fpa_sequential")
    else()
      set(fixture "dhfr_analyze_double_sequential")
    endif()
    tinkerhp_extract_ctest_line(
      "${tests}" set_tests_properties "${expected_parallel}" parallel_properties)
    string(FIND "${parallel_properties}" "PROCESSORS" processors_index)
    string(FIND "${parallel_properties}" "2" processor_count_index)
    string(FIND "${parallel_properties}" "FIXTURES_REQUIRED" fixture_property_index)
    string(FIND "${parallel_properties}" "${fixture}" fixture_index)
    if(processors_index EQUAL -1 OR processor_count_index EQUAL -1
        OR fixture_property_index EQUAL -1 OR fixture_index EQUAL -1)
      message(FATAL_ERROR "${name} parallel DHFR Analyze test has incomplete MPI fixture properties")
    endif()
  endif()
endfunction()

function(tinkerhp_assert_parallel_bench6_fpa_registration name fpa parallel expected)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DBUILD_TESTING=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=MIXED
      -DTINKERHP_ENABLE_FPA=${fpa}
      -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=${parallel}
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} parallel Bench6 FPA scientific-test configuration failed")
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  string(REGEX MATCHALL
    "add_test\\(\\[=\\[tinkerhp-parallel-scientific-dynamic-bench6-fpa-2\\]=\\]"
    registered "${tests}")
  list(LENGTH registered registration_count)
  if(NOT expected)
    if(NOT registration_count EQUAL 0)
      message(FATAL_ERROR "${name} unexpectedly registered parallel Bench6 FPA")
    endif()
    return()
  endif()
  if(NOT registration_count EQUAL 1)
    message(FATAL_ERROR "${name} did not register parallel Bench6 FPA exactly once")
  endif()
  foreach(required
      "tinkerhp-parallel-scientific-dynamic-bench6-fpa-2"
      "--mpi-ranks\" \"2\""
      "--feature\" \"FPA\""
      "--dynamic-energy-threshold\" \"1e-4\""
      "--dynamic-parallel-initial-threshold\" \"8.1e-7\""
      "--dynamic-parallel-tail-threshold\" \"4.3e-6\""
      "--dynamic-energy-acceptance-ratio\" \"0.43\""
      "--dynamic-parallel-start-threshold\" \"5e-8\""
      "--dynamic-temperature-target\" \"300\""
      "bench6_r.fpa.dyn.ref"
      "bench6\" \"50\" \"2\" \"20\" \"2\" \"300\" \"-k\" \"bench6_r"
      "parallel-scientific-test-contract")
    string(FIND "${tests}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "parallel Bench6 FPA scientific test is missing ${required}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_fortran_ninja_preprocess_definitions name source)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  file(READ "${build_dir}/build.ninja" ninja)
  string(FIND "${ninja}" "${source}-pp.f90 |" source_index)
  if(source_index EQUAL -1)
    message(FATAL_ERROR "${name} is missing the preprocessing rule for ${source} in build.ninja")
  endif()
  string(SUBSTRING "${ninja}" ${source_index} 1000 preprocess_rule)
  foreach(definition IN LISTS ARGN)
    string(REGEX MATCH "DEFINES = [^\n]*${definition}" definition_match "${preprocess_rule}")
    if(NOT definition_match)
      message(FATAL_ERROR "${name} does not pass ${definition} to the Fortran preprocessing scan for ${source}")
    endif()
  endforeach()

  string(FIND "${ninja}" "${source}.o: Fortran_COMPILER" source_index)
  if(source_index EQUAL -1)
    message(FATAL_ERROR "${name} is missing the compile rule for ${source} in build.ninja")
  endif()
  string(SUBSTRING "${ninja}" ${source_index} 1000 compile_rule)
  string(REGEX MATCH "FLAGS = [^\n]*(-cpp|-D[A-Za-z0-9_])" leaked_preprocessor_flags "${compile_rule}")
  if(leaked_preprocessor_flags)
    message(FATAL_ERROR "${name} passes preprocessor flags to compilation of ${source}-pp.f90: ${leaked_preprocessor_flags}")
  endif()
endfunction()

function(tinkerhp_assert_fortran_ninja_preprocess_definitions_absent name source)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  file(READ "${build_dir}/build.ninja" ninja)
  string(FIND "${ninja}" "${source}-pp.f90 |" source_index)
  if(source_index EQUAL -1)
    message(FATAL_ERROR "${name} is missing the preprocessing rule for ${source} in build.ninja")
  endif()
  string(SUBSTRING "${ninja}" ${source_index} 1000 preprocess_rule)
  foreach(definition IN LISTS ARGN)
    string(FIND "${preprocess_rule}" "${definition}" definition_index)
    if(NOT definition_index EQUAL -1)
      message(FATAL_ERROR "${name} unexpectedly passes ${definition} to the Ninja preprocessing scan for ${source}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_fortran_makefile_preprocess_definitions)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/fortran-makefile-preprocess")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G "Unix Makefiles"
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DCMAKE_C_COMPILER=gcc
      -DCMAKE_CXX_COMPILER=g++
      -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_PRECISION=MIXED
      -DTINKERHP_LINK_MODE=SHARED
      -DTINKERHP_ENABLE_FPA=ON
      -DTINKERHP_ENABLE_COLVARS=ON
      -DTINKERHP_GPU_ARCHITECTURES=75
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Unix Makefiles Fortran preprocessing configuration failed")
  endif()

  set(makefile_flag_files
    "2decomp_fft/CMakeFiles/tinkerhp_2decomp_fft.dir/flags.make"
    "CMakeFiles/tinkerhp_fortran_gpu.dir/flags.make"
    "CMakeFiles/tinkerhp_cuda_fortran.dir/flags.make"
  )
  set(makefile_definitions -D_OPENACC -D_CUDA -D_CUDA)
  foreach(flag_file definition IN ZIP_LISTS makefile_flag_files makefile_definitions)
    file(READ "${build_dir}/${flag_file}" flags)
    string(FIND "${flags}" "${definition}" definition_index)
    if(definition_index EQUAL -1)
      message(FATAL_ERROR
        "Unix Makefiles does not pass ${definition} to the Fortran preprocessing scan in ${flag_file}"
      )
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_nvhpc_makefile_fortran_launcher)
  set(fixture_dir "${TINKERHP_VALIDATION_DIR}/nvhpc-makefile-fortran-launcher")
  set(source_dir "${fixture_dir}/source")
  set(build_dir "${fixture_dir}/build")
  set(launcher "${fixture_dir}/launcher.sh")
  set(fake_compiler "${fixture_dir}/fake-fortran-compiler.sh")
  set(arguments_file "${fixture_dir}/compiler-arguments.txt")
  file(REMOVE_RECURSE "${fixture_dir}")
  file(MAKE_DIRECTORY "${source_dir}" "${build_dir}")

  set(TINKERHP_MAKEFILE_LAUNCHER_SOURCE_DIR "${source_dir}")
  configure_file(
    "${TINKERHP_SOURCE_DIR}/cmake/TinkerHPNVHPCMakeFortranLauncher.sh.in"
    "${launcher}"
    @ONLY
  )
  file(CHMOD "${launcher}"
    PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE
  )
  file(WRITE "${fake_compiler}" "#!/bin/sh\nprintf '%s\\n' \"$@\" > '${arguments_file}'\n")
  file(CHMOD "${fake_compiler}"
    PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE
  )

  execute_process(
    COMMAND "${launcher}" "${fake_compiler}"
      -acc -D_OPENACC -c "${source_dir}/eliaison1.cu.f90" -o output.o
    WORKING_DIRECTORY "${build_dir}"
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "NVHPC Makefiles Fortran launcher fixture failed")
  endif()

  file(READ "${arguments_file}" arguments)
  string(FIND "${arguments}" "-D_OPENACC" openacc_definition_index)
  if(NOT openacc_definition_index EQUAL -1)
    message(FATAL_ERROR "NVHPC Makefiles Fortran launcher does not remove -D_OPENACC after -acc")
  endif()
  string(FIND "${arguments}" "../source/eliaison1.cu.f90" relative_source_index)
  if(relative_source_index EQUAL -1)
    message(FATAL_ERROR "NVHPC Makefiles Fortran launcher does not relativize project Fortran sources")
  endif()

  execute_process(
    COMMAND "${launcher}" "${fake_compiler}"
      -cuda -D_CUDA -c "${source_dir}/eliaison1.cu.f90" -o output.o
    WORKING_DIRECTORY "${build_dir}"
    RESULT_VARIABLE result
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "NVHPC Makefiles CUDA Fortran launcher fixture failed")
  endif()
  file(READ "${arguments_file}" arguments)
  string(FIND "${arguments}" "-D_CUDA" cuda_definition_index)
  if(cuda_definition_index EQUAL -1)
    message(FATAL_ERROR "NVHPC Makefiles Fortran launcher unexpectedly removes -D_CUDA")
  endif()
endfunction()

function(tinkerhp_assert_makefile_conditional_module_dependencies)
  set(fixture_dir "${TINKERHP_VALIDATION_DIR}/makefile-conditional-modules")
  set(source_dir "${fixture_dir}/source")
  set(build_dir "${fixture_dir}/build")
  file(REMOVE_RECURSE "${fixture_dir}")
  file(MAKE_DIRECTORY "${source_dir}")
  file(WRITE "${source_dir}/CMakeLists.txt" [=[
cmake_minimum_required(VERSION 3.31)
project(tinkerhp_makefile_conditional_modules LANGUAGES Fortran)
add_library(conditional_modules OBJECT
  cuda_provider.F90
  cuda_consumer.F90
  openacc_provider.F90
  openacc_consumer.F90
)
target_compile_definitions(conditional_modules PRIVATE _CUDA _OPENACC)
]=])
  file(WRITE "${source_dir}/cuda_provider.F90" [=[
#ifdef _CUDA
module cuda_utility_fixture
end module cuda_utility_fixture
#endif
]=])
  file(WRITE "${source_dir}/cuda_consumer.F90" [=[
module echargecu
#ifdef _CUDA
use cuda_utility_fixture
#endif
end module echargecu
]=])
  file(WRITE "${source_dir}/openacc_provider.F90" [=[
#ifdef _OPENACC
module utilacc
end module utilacc
#endif
]=])
  file(WRITE "${source_dir}/openacc_consumer.F90" [=[
module empolegpu
#ifdef _OPENACC
use utilacc
#endif
end module empolegpu
]=])

  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${source_dir}" -B "${build_dir}" -G "Unix Makefiles"
      -DCMAKE_Fortran_COMPILER=gfortran
    RESULT_VARIABLE configure_result
  )
  if(NOT configure_result EQUAL 0)
    message(FATAL_ERROR "Unix Makefiles conditional-module fixture configuration failed")
  endif()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" --build "${build_dir}"
    RESULT_VARIABLE build_result
  )
  if(NOT build_result EQUAL 0)
    message(FATAL_ERROR "Unix Makefiles conditional-module fixture build failed")
  endif()

  file(READ "${build_dir}/CMakeFiles/conditional_modules.dir/depend.make" dependencies)
  foreach(expected
      "cuda_consumer.F90.o: CMakeFiles/conditional_modules.dir/cuda_utility_fixture.mod.stamp"
      "openacc_consumer.F90.o: CMakeFiles/conditional_modules.dir/utilacc.mod.stamp")
    string(FIND "${dependencies}" "${expected}" dependency_index)
    if(dependency_index EQUAL -1)
      message(FATAL_ERROR
        "Unix Makefiles does not retain the conditional module dependency ${expected}"
      )
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_compatibility_make_source_classification)
  set(fixture_dir "${TINKERHP_VALIDATION_DIR}/compatibility-make-submodules")
  file(REMOVE_RECURSE "${fixture_dir}")
  file(MAKE_DIRECTORY "${fixture_dir}")
  file(READ "${TINKERHP_SOURCE_DIR}/source/Makefile.pgi" compatibility_make)
  string(FIND "${compatibility_make}"
    "sm_%.gpu.o: $(src_dir)/sm_%.gpu.f90" specialized_gpu_submodule_rule_index)
  if(specialized_gpu_submodule_rule_index EQUAL -1)
    message(FATAL_ERROR "Compatibility Make is missing the specialized GPU submodule rule")
  endif()
  file(WRITE "${fixture_dir}/depend.mk" "# fixture dependencies\n")
  file(WRITE "${fixture_dir}/Makefile"
    "include ${TINKERHP_SOURCE_DIR}/source/Makefile.pgi\n\nprint-submodule-inventory:\n\t@:\n")
  foreach(source
      sm_ordinary.f90
      sm_openacc.gpu.f90
      sm_cuda.cu.f90)
    file(WRITE "${fixture_dir}/${source}" "! make-rule fixture\n")
  endforeach()
  file(WRITE "${fixture_dir}/ordinary.gpu.f90" "! ordinary OpenACC fixture\n")
  file(WRITE "${fixture_dir}/legacygpu.f90" "! retired filename fixture\n")

  execute_process(
    COMMAND make -n -f "${TINKERHP_SOURCE_DIR}/source/Makefile.pgi"
      "src_dir=${fixture_dir}"
      "MOD_SRCS=sm_ordinary.f90 sm_openacc.gpu.f90"
      "DEV_F_SRCS=sm_cuda.cu.f90"
      "RunF77=fortran-openacc"
      "RunCUFC=fortran-cuda"
      "GPUFLAGS=OPENACC_FLAGS"
      "CUFFLAGS=CUDA_FORTRAN_FLAGS"
      build_mod
    WORKING_DIRECTORY "${fixture_dir}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Compatibility Make canonical submodule fixture failed: ${error}")
  endif()

  foreach(expected
      "OPENACC_FLAGS -I${fixture_dir} -c ${fixture_dir}/sm_ordinary.f90 -o sm_ordinary.o"
      "OPENACC_FLAGS -I${fixture_dir} -c ${fixture_dir}/sm_openacc.gpu.f90 -o sm_openacc.gpu.o"
      "CUDA_FORTRAN_FLAGS -I${fixture_dir} -c ${fixture_dir}/sm_cuda.cu.f90 -o cuf.sm_cuda.o")
    string(FIND "${output}" "${expected}" expected_index)
    if(expected_index EQUAL -1)
      message(FATAL_ERROR "Compatibility Make does not select the expected canonical submodule rule: ${expected}")
    endif()
  endforeach()

  execute_process(
    COMMAND make -prRn -f "${fixture_dir}/Makefile"
      "src_dir=${fixture_dir}"
      print-submodule-inventory
    WORKING_DIRECTORY "${fixture_dir}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE make_database
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Compatibility Make submodule inventory fixture failed: ${error}")
  endif()
  string(REGEX MATCH
    "build_mod:[^\n]*sm_openacc\\.gpu\\.o[^\n]*sm_ordinary\\.o[^\n]*cuf\\.sm_cuda\\.o"
    module_phase_match "${make_database}")
  if(module_phase_match STREQUAL "")
    message(FATAL_ERROR "Compatibility Make does not place discovered canonical submodules in build_mod")
  endif()

  execute_process(
    COMMAND make -n -f "${TINKERHP_SOURCE_DIR}/source/Makefile.pgi"
      "src_dir=${fixture_dir}"
      "RunF77=fortran"
      "GPUFLAGS=OPENACC_FLAGS"
      "FFLAGS=HOST_FLAGS"
      "INC_FFTDECOMP=${fixture_dir}"
      ordinary.gpu.o
    WORKING_DIRECTORY "${fixture_dir}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE ordinary_output
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Compatibility Make ordinary GPU filename fixture failed: ${error}")
  endif()
  foreach(expected
      "fortran OPENACC_FLAGS -I${fixture_dir} -c ${fixture_dir}/ordinary.gpu.f90 -o ordinary.gpu.o")
    string(FIND "${ordinary_output}" "${expected}" expected_index)
    if(expected_index EQUAL -1)
      message(FATAL_ERROR "Compatibility Make does not select the generic ordinary GPU rule: ${expected}")
    endif()
  endforeach()

  execute_process(
    COMMAND make -n -f "${TINKERHP_SOURCE_DIR}/source/Makefile.pgi"
      "src_dir=${fixture_dir}"
      "RunF77=fortran"
      "GPUFLAGS=OPENACC_FLAGS"
      "FFLAGS=HOST_FLAGS"
      "INC_FFTDECOMP=${fixture_dir}"
      legacygpu.o
    WORKING_DIRECTORY "${fixture_dir}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE retired_output
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Compatibility Make retired filename fixture failed: ${error}")
  endif()
  string(FIND "${retired_output}" "OPENACC_FLAGS" retired_gpu_rule_index)
  string(FIND "${retired_output}" "HOST_FLAGS" fallback_rule_index)
  if(NOT retired_gpu_rule_index EQUAL -1 OR fallback_rule_index EQUAL -1)
    message(FATAL_ERROR "Compatibility Make still selects the legacy undotted GPU rule: ${retired_output}")
  endif()
endfunction()

function(tinkerhp_assert_compatibility_make_submodule_dependencies)
  set(fixture_dir "${TINKERHP_VALIDATION_DIR}/compatibility-make-submodule-dependencies")
  file(REMOVE_RECURSE "${fixture_dir}")
  file(MAKE_DIRECTORY "${fixture_dir}")
  file(COPY "${TINKERHP_SOURCE_DIR}/source/depend.py" DESTINATION "${fixture_dir}")
  file(WRITE "${fixture_dir}/MOD_memory.f90" "module memory_fixture\nend module memory_fixture\n")
  file(WRITE "${fixture_dir}/MOD_parent.f90" "module parent_module\nend module parent_module\n")
  file(WRITE "${fixture_dir}/MOD_shared.f90" "module shared_module\nend module shared_module\n")
  file(WRITE "${fixture_dir}/fixture.inc.f90" "! include dependency fixture\n")
  file(WRITE "${fixture_dir}/sm_ordinary.f90"
    "submodule (PARENT_MODULE) ordinary_implementation\nuse tinmemory\nuse shared_module\n#include \"fixture.inc.f90\"\ncontains\nend submodule ordinary_implementation\n")
  file(WRITE "${fixture_dir}/sm_openacc.gpu.f90"
    "submodule(parent_module) openacc_implementation\ncontains\nend submodule openacc_implementation\n")
  file(WRITE "${fixture_dir}/MOD_device_parent.cu.f90"
    "module device_parent\nend module device_parent\n")
  file(WRITE "${fixture_dir}/sm_cuda.cu.f90"
    "submodule (device_parent) cuda_implementation\ncontains\nend submodule cuda_implementation\n")

  find_program(python3_executable NAMES python3 REQUIRED)
  execute_process(
    COMMAND "${python3_executable}" "${fixture_dir}/depend.py" host
    WORKING_DIRECTORY "${fixture_dir}"
    RESULT_VARIABLE result
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Compatibility Make host dependency fixture failed: ${error}")
  endif()
  file(READ "${fixture_dir}/depend.mk" host_dependencies)
  foreach(expected
      "sm_ordinary.o: ${fixture_dir}/fixture.inc.f90 MOD_memory.o MOD_parent.o MOD_shared.o"
      "sm_openacc.gpu.o: MOD_parent.o")
    string(FIND "${host_dependencies}" "${expected}" expected_index)
    if(expected_index EQUAL -1)
      message(FATAL_ERROR "Compatibility Make host dependencies omit ${expected}")
    endif()
  endforeach()
  string(REGEX MATCHALL "sm_ordinary\\.o:[^\n]*" ordinary_rules "${host_dependencies}")
  if(NOT ordinary_rules STREQUAL
      "sm_ordinary.o: ${fixture_dir}/fixture.inc.f90 MOD_memory.o MOD_parent.o MOD_shared.o")
    message(FATAL_ERROR "Compatibility Make emits a duplicate or unexpected ordinary submodule prerequisite")
  endif()
  string(FIND "${host_dependencies}" "cuf." device_index)
  if(NOT device_index EQUAL -1)
    message(FATAL_ERROR "Compatibility Make host dependencies include CUDA Fortran sources")
  endif()

  execute_process(
    COMMAND "${python3_executable}" "${fixture_dir}/depend.py" device
    WORKING_DIRECTORY "${fixture_dir}"
    RESULT_VARIABLE result
    ERROR_VARIABLE error
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Compatibility Make device dependency fixture failed: ${error}")
  endif()
  file(READ "${fixture_dir}/depend.mk" device_dependencies)
  string(FIND "${device_dependencies}"
    "cuf.sm_cuda.o: cuf.MOD_device_parent.o" expected_index)
  if(expected_index EQUAL -1)
    message(FATAL_ERROR
      "Compatibility Make device dependencies omit the CUDA Fortran submodule parent prerequisite"
    )
  endif()
  string(REGEX MATCHALL "cuf\\.sm_cuda\\.o:[^\n]*" cuda_rules "${device_dependencies}")
  if(NOT cuda_rules STREQUAL "cuf.sm_cuda.o: cuf.MOD_device_parent.o")
    message(FATAL_ERROR "Compatibility Make emits a duplicate or unexpected CUDA Fortran submodule prerequisite")
  endif()
endfunction()

function(tinkerhp_find_preset_index result kind name)
  string(JSON length LENGTH "${presets}" ${kind})
  set(found -1)
  math(EXPR last "${length} - 1")
  foreach(index RANGE ${last})
    string(JSON candidate GET "${presets}" ${kind} ${index} name)
    if(candidate STREQUAL name)
      set(found ${index})
    endif()
  endforeach()
  set(${result} ${found} PARENT_SCOPE)
endfunction()

function(tinkerhp_find_public_preset_index result name)
  string(JSON length LENGTH "${public_presets}" configurePresets)
  set(found -1)
  math(EXPR last "${length} - 1")
  foreach(index RANGE ${last})
    string(JSON candidate GET "${public_presets}" configurePresets ${index} name)
    if(candidate STREQUAL name)
      set(found ${index})
    endif()
  endforeach()
  set(${result} ${found} PARENT_SCOPE)
endfunction()

function(tinkerhp_assert_preset_entry name kind)
  tinkerhp_find_preset_index(index ${kind} ${name})
  if(index EQUAL -1)
    message(FATAL_ERROR "Missing ${kind} entry for ${name}")
  endif()
endfunction()

function(tinkerhp_assert_preset_reference name kind)
  tinkerhp_find_preset_index(index ${kind} ${name})
  if(index EQUAL -1)
    message(FATAL_ERROR "Missing ${kind} entry for ${name}")
  endif()
  string(JSON configure_name GET "${presets}" ${kind} ${index} configurePreset)
  if(NOT configure_name STREQUAL name)
    message(FATAL_ERROR "${kind} entry ${name} refers to ${configure_name}")
  endif()
endfunction()

function(tinkerhp_assert_preset_metadata name description parent)
  tinkerhp_find_preset_index(index configurePresets ${name})
  if(index EQUAL -1)
    message(FATAL_ERROR "Missing configurePresets entry for ${name}")
  endif()
  string(JSON actual_description GET "${presets}" configurePresets ${index} description)
  string(JSON display_name GET "${presets}" configurePresets ${index} displayName)
  string(JSON binary_dir GET "${presets}" configurePresets ${index} binaryDir)
  if(NOT actual_description STREQUAL description
      OR NOT display_name STREQUAL description
      OR NOT binary_dir STREQUAL "\${sourceDir}/build/${name}")
    message(FATAL_ERROR "${name} has incorrect description, display name, or binary directory")
  endif()
  if(NOT parent STREQUAL "")
    string(JSON inherited GET "${presets}" configurePresets ${index} inherits)
    if(NOT inherited STREQUAL parent)
      message(FATAL_ERROR "${name} should inherit ${parent}, not ${inherited}")
    endif()
  endif()
endfunction()

function(tinkerhp_assert_preset_cache name variable expected)
  tinkerhp_find_preset_index(index configurePresets ${name})
  string(JSON actual GET "${presets}" configurePresets ${index} cacheVariables ${variable})
  if(NOT actual STREQUAL expected)
    message(FATAL_ERROR "${name} has ${variable}=${actual}, expected ${expected}")
  endif()
endfunction()

function(tinkerhp_assert_preset_binary_dir name)
  tinkerhp_find_preset_index(index configurePresets ${name})
  string(JSON actual GET "${presets}" configurePresets ${index} binaryDir)
  if(NOT actual STREQUAL "\${sourceDir}/build/${name}")
    message(FATAL_ERROR "${name} has binary directory ${actual}")
  endif()
endfunction()

function(tinkerhp_assert_effective_cache name variable expected)
  set(current ${name})
  set(seen)
  while(TRUE)
    list(FIND seen ${current} seen_index)
    if(NOT seen_index EQUAL -1)
      message(FATAL_ERROR "${name} has a preset inheritance cycle")
    endif()
    list(APPEND seen ${current})
    tinkerhp_find_preset_index(index configurePresets ${current})
    if(index EQUAL -1)
      message(FATAL_ERROR "${name} has unresolved preset inheritance through ${current}")
    endif()
    set(json_error "")
    string(JSON actual ERROR_VARIABLE json_error GET
      "${presets}" configurePresets ${index} cacheVariables ${variable})
    if(json_error STREQUAL "NOTFOUND")
      if(NOT actual STREQUAL expected)
        message(FATAL_ERROR "${name} resolves ${variable}=${actual}, expected ${expected}")
      endif()
      return()
    endif()
    set(json_error "")
    string(JSON inherited ERROR_VARIABLE json_error GET
      "${presets}" configurePresets ${index} inherits)
    if(NOT json_error STREQUAL "NOTFOUND")
      message(FATAL_ERROR "${name} has no ${variable} value in its inheritance chain")
    endif()
    set(current ${inherited})
  endwhile()
endfunction()

function(tinkerhp_assert_preset_generator name expected)
  tinkerhp_find_preset_index(index configurePresets ${name})
  string(JSON actual GET "${presets}" configurePresets ${index} generator)
  if(NOT actual STREQUAL expected)
    message(FATAL_ERROR "${name} uses ${actual}, expected ${expected}")
  endif()
endfunction()

function(tinkerhp_assert_effective_generator name expected)
  set(current ${name})
  set(seen)
  while(TRUE)
    list(FIND seen ${current} seen_index)
    if(NOT seen_index EQUAL -1)
      message(FATAL_ERROR "${name} has a preset inheritance cycle")
    endif()
    list(APPEND seen ${current})
    tinkerhp_find_preset_index(index configurePresets ${current})
    if(index EQUAL -1)
      message(FATAL_ERROR "${name} has unresolved preset inheritance through ${current}")
    endif()
    set(json_error "")
    string(JSON actual ERROR_VARIABLE json_error GET
      "${presets}" configurePresets ${index} generator)
    if(json_error STREQUAL "NOTFOUND")
      if(NOT actual STREQUAL expected)
        message(FATAL_ERROR "${name} resolves generator ${actual}, expected ${expected}")
      endif()
      return()
    endif()
    set(json_error "")
    string(JSON inherited ERROR_VARIABLE json_error GET
      "${presets}" configurePresets ${index} inherits)
    if(NOT json_error STREQUAL "NOTFOUND")
      message(FATAL_ERROR "${name} has no generator in its inheritance chain")
    endif()
    set(current ${inherited})
  endwhile()
endfunction()

function(tinkerhp_assert_preset_absent name kind)
  tinkerhp_find_preset_index(index ${kind} ${name})
  if(NOT index EQUAL -1)
    message(FATAL_ERROR "Obsolete ${kind} entry ${name} is still registered")
  endif()
endfunction()

function(tinkerhp_assert_preset_inherits name parent)
  tinkerhp_find_preset_index(index configurePresets ${name})
  string(JSON inherited GET "${presets}" configurePresets ${index} inherits)
  if(NOT inherited STREQUAL parent)
    message(FATAL_ERROR "${name} should inherit ${parent}, not ${inherited}")
  endif()
endfunction()

# Resolves a user preset's variable through its public parent. The parent hop
# rebinds ${presets} to the public file because tinkerhp_assert_effective_cache
# walks only ${presets}.
function(tinkerhp_assert_user_preset_effective_cache name variable expected)
  tinkerhp_find_preset_index(index configurePresets ${name})
  set(json_error "")
  string(JSON actual ERROR_VARIABLE json_error GET
    "${presets}" configurePresets ${index} cacheVariables ${variable})
  if(json_error STREQUAL "NOTFOUND")
    if(NOT actual STREQUAL expected)
      message(FATAL_ERROR "${name} has ${variable}=${actual}, expected ${expected}")
    endif()
    return()
  endif()
  string(JSON parent GET "${presets}" configurePresets ${index} inherits)
  set(presets "${public_presets}")
  tinkerhp_assert_effective_cache(${parent} ${variable} ${expected})
endfunction()

function(tinkerhp_assert_user_preset_chain name)
  set(current ${name})
  set(seen)
  while(TRUE)
    list(FIND seen ${current} seen_index)
    if(NOT seen_index EQUAL -1)
      message(FATAL_ERROR "${name} has a preset inheritance cycle")
    endif()
    list(APPEND seen ${current})
    tinkerhp_find_preset_index(index configurePresets ${current})
    if(NOT index EQUAL -1)
      set(json_error "")
      string(JSON inherited ERROR_VARIABLE json_error GET
        "${presets}" configurePresets ${index} inherits)
      if(NOT json_error STREQUAL "NOTFOUND")
        message(FATAL_ERROR "${name} has no inherited parent at ${current}")
      endif()
      set(current ${inherited})
      continue()
    endif()
    tinkerhp_find_public_preset_index(public_index ${current})
    if(NOT public_index EQUAL -1)
      set(json_error "")
      string(JSON inherited ERROR_VARIABLE json_error GET
        "${public_presets}" configurePresets ${public_index} inherits)
      if(NOT json_error STREQUAL "NOTFOUND")
        return()
      endif()
      set(current ${inherited})
      continue()
    endif()
    message(FATAL_ERROR "${name} has unresolved inheritance through ${current}")
  endwhile()
endfunction()

function(tinkerhp_assert_preset name)
  tinkerhp_assert_preset_entry(${name} configurePresets)
  tinkerhp_assert_preset_reference(${name} buildPresets)
  tinkerhp_assert_preset_reference(${name} testPresets)
endfunction()

function(tinkerhp_assert_shared_preset name precision base)
  tinkerhp_assert_preset_reference(${name} buildPresets)
  tinkerhp_assert_preset_metadata(
    ${name} "GPU All Arch ${precision} Shared Core Ninja" ${base})
  if(precision STREQUAL "double")
    set(internal_precision DOUBLE)
  else()
    set(internal_precision MIXED)
  endif()
  tinkerhp_assert_effective_generator(${name} Ninja)
  tinkerhp_assert_effective_cache(${name} TINKERHP_GPU_ARCHITECTURES all)
  tinkerhp_assert_effective_cache(${name} TINKERHP_PRECISION ${internal_precision})
  tinkerhp_assert_effective_cache(${name} TINKERHP_ENABLE_FPA ON)
  tinkerhp_assert_effective_cache(${name} TINKERHP_ENABLE_COLVARS OFF)
  tinkerhp_assert_effective_cache(${name} TINKERHP_ENABLE_NN OFF)
  tinkerhp_assert_effective_cache(${name} TINKERHP_ENABLE_PLUMED OFF)
  tinkerhp_assert_effective_cache(${name} TINKERHP_LINK_MODE SHARED)
endfunction()

function(tinkerhp_assert_no_preset_prefix prefix kind)
  string(JSON length LENGTH "${presets}" ${kind})
  math(EXPR last "${length} - 1")
  foreach(index RANGE ${last})
    string(JSON candidate GET "${presets}" ${kind} ${index} name)
    string(FIND "${candidate}" "${prefix}" prefix_index)
    if(prefix_index EQUAL 0)
      message(FATAL_ERROR "Unexpected ${kind} entry ${candidate} with private preset prefix ${prefix}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_nn_mlpot_analyze_registration
    name tests build_dir variant executable precision fpa colvars)
  set(baseline_name
    "tinkerhp-functional-analyze-mlpot-only-watersmall-${variant}-one-rank")
  set(parallel_name
    "tinkerhp-functional-analyze-mlpot-only-watersmall-${variant}-two-ranks")
  set(output_root "${build_dir}/mlpot-only-analyze-${variant}")
  set(fixture "mlpot_only_analyze_${variant}_one_rank")

  set(common_command_checks
    "${TINKERHP_SOURCE_DIR}/tests/runtime_refactor_oracle.py"
    "--executable\" \"${build_dir}/bin/${executable}"
    "--build-report\" \"${build_dir}/tinkerhp-build-report.txt"
    "--precision\" \"${precision}"
    "--backend\" \"GPU"
    "--mpi-launcher\" \"mpirun"
    "--fixture-dir\" \"${TINKERHP_SOURCE_DIR}/examples"
    "--key\" \"watersmall_ml.key"
    "--primary-xyz\" \"watersmall.xyz"
    "--fixture\" \"watersmall.xyz"
    "--fixture\" \"watersmall_ml.key"
    "--model-file\" \"${TINKERHP_SOURCE_DIR}/ml_models/ani2x.fnx"
    "--replace-output-dir"
    "\"--\" \"watersmall\" \"E\" \"-k\" \"watersmall_ml.key")

  tinkerhp_extract_ctest_line(
    "${tests}" add_test "${baseline_name}" baseline_registration)
  if(baseline_registration STREQUAL "")
    message(FATAL_ERROR "${name} did not register ${baseline_name}")
  endif()
  set(baseline_command_checks
    ${common_command_checks}
    "--profile\" \"analyze-baseline"
    "--mpi-ranks\" \"1"
    "--mpi-layout\" \"1x1x1"
    "--output-dir\" \"${output_root}/one-rank")
  foreach(required IN LISTS baseline_command_checks)
    string(FIND "${baseline_registration}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${baseline_name} command is missing ${required}")
    endif()
  endforeach()
  tinkerhp_extract_ctest_line(
    "${tests}" set_tests_properties "${baseline_name}" baseline_properties)
  foreach(required
      "LABELS \"scope:integration;claim:functional;method:conformance\""
      "ENVIRONMENT \"OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader\""
      "FIXTURES_SETUP \"${fixture}\""
      "PROCESSORS \"1\""
      "RUN_SERIAL \"TRUE\"")
    string(FIND "${baseline_properties}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${baseline_name} properties are missing ${required}")
    endif()
  endforeach()

  tinkerhp_extract_ctest_line(
    "${tests}" add_test "${parallel_name}" parallel_registration)
  if(parallel_registration STREQUAL "")
    message(FATAL_ERROR "${name} did not register ${parallel_name}")
  endif()
  set(parallel_command_checks
    ${common_command_checks}
    "--profile\" \"analyze"
    "--mpi-ranks\" \"2"
    "--mpi-layout\" \"1x1x2"
    "--sequential-report\" \"${output_root}/one-rank/report.json"
    "--expected-decomposition\" \"auto"
    "--output-dir\" \"${output_root}/two-ranks")
  foreach(required IN LISTS parallel_command_checks)
    string(FIND "${parallel_registration}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${parallel_name} command is missing ${required}")
    endif()
  endforeach()
  foreach(registration IN ITEMS
      "${baseline_registration}" "${parallel_registration}")
    string(FIND "${registration}" "--feature\" \"FPA" fpa_index)
    if(precision STREQUAL "MIXED" AND fpa AND fpa_index EQUAL -1)
      message(FATAL_ERROR "${name} Analyze registration omits its FPA feature")
    elseif((NOT precision STREQUAL "MIXED" OR NOT fpa) AND NOT fpa_index EQUAL -1)
      message(FATAL_ERROR "${name} Analyze registration declares unsupported FPA")
    endif()
    string(FIND "${registration}" "--feature\" \"COLVARS" colvars_index)
    if(colvars AND colvars_index EQUAL -1)
      message(FATAL_ERROR "${name} Analyze registration omits its Colvars feature")
    elseif(NOT colvars AND NOT colvars_index EQUAL -1)
      message(FATAL_ERROR "${name} Analyze registration declares disabled Colvars")
    endif()
  endforeach()

  tinkerhp_extract_ctest_line(
    "${tests}" set_tests_properties "${parallel_name}" parallel_properties)
  foreach(required
      "LABELS \"scope:integration;claim:functional;claim:numerical-regression;method:differential\""
      "ENVIRONMENT \"OMPI_MCA_oob_tcp_if_include=lo;OMPI_MCA_btl=self,vader\""
      "FIXTURES_REQUIRED \"${fixture}\""
      "PROCESSORS \"2\""
      "RUN_SERIAL \"TRUE\"")
    string(FIND "${parallel_properties}" "${required}" required_index)
    if(required_index EQUAL -1)
      message(FATAL_ERROR "${parallel_name} properties are missing ${required}")
    endif()
  endforeach()

  set(existing_tests
    tinkerhp-runtime-refactor-oracle-contract
    tinkerhp-cmake-configuration-contract)
  if(precision STREQUAL "DOUBLE")
    list(APPEND existing_tests tinkerhp-functional-analyze-beads-watersmall-double)
  elseif(fpa)
    list(APPEND existing_tests tinkerhp-functional-analyze-beads-watersmall-fpa)
  endif()
  foreach(existing_test IN LISTS existing_tests)
    tinkerhp_extract_ctest_line(
      "${tests}" add_test "${existing_test}" existing_registration)
    if(existing_registration STREQUAL "")
      message(FATAL_ERROR "${name} lost existing CTest identifier ${existing_test}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_non_nn_test_baseline name tests)
  string(FIND
    "${tests}" "tinkerhp-functional-analyze-mlpot-only-watersmall-nn-" registration_index)
  if(NOT registration_index EQUAL -1)
    message(FATAL_ERROR "${name} unexpectedly registered NN-only Analyze tests")
  endif()
  foreach(existing_test
      tinkerhp-runtime-refactor-oracle-contract
      tinkerhp-cmake-configuration-contract)
    tinkerhp_extract_ctest_line(
      "${tests}" add_test "${existing_test}" existing_registration)
    if(existing_registration STREQUAL "")
      message(FATAL_ERROR "${name} lost existing CTest identifier ${existing_test}")
    endif()
  endforeach()
endfunction()

function(tinkerhp_assert_no_nn_mlpot_analyze_registration name build_dir colvars)
  set(command
    "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
    -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
    -DBUILD_TESTING=ON
    -DCMAKE_C_COMPILER=gcc
    -DCMAKE_CXX_COMPILER=g++
    -DCMAKE_Fortran_COMPILER=gfortran
    -DTINKERHP_PRECISION=MIXED
    -DTINKERHP_ENABLE_FPA=ON
    -DTINKERHP_ENABLE_NN=OFF
    -DTINKERHP_ENABLE_COLVARS=${colvars}
    -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=OFF)
  execute_process(COMMAND ${command} RESULT_VARIABLE result)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} configuration failed")
  endif()
  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  tinkerhp_assert_non_nn_test_baseline("${name}" "${tests}")
endfunction()

function(tinkerhp_write_fake_python path version modules has_library)
  file(WRITE "${path}" "#!/bin/sh\nif [ \"$1\" = \"-c\" ]; then\n  case \"$2\" in\n    *version_info*) echo \"${version}\"; exit 0 ;;\n    *sysconfig*) printf '%s\\n%s\\n' '/fake-deephp/lib' 'libpython3.11.so'; exit 0 ;;\n    *) exit ${modules} ;;\n  esac\nfi\nexit 0\n")
  set(library_dir "${path}.lib")
  set(library_name "libpython3.11.so")
  if(has_library)
    file(MAKE_DIRECTORY "${library_dir}")
    file(WRITE "${library_dir}/${library_name}" "fake shared library")
  else()
    set(library_dir "")
    set(library_name "")
  endif()
  file(READ "${path}" fake_python)
  string(REPLACE "/fake-deephp/lib" "${library_dir}" fake_python "${fake_python}")
  string(REPLACE "libpython3.11.so" "${library_name}" fake_python "${fake_python}")
  file(WRITE "${path}" "${fake_python}")
  file(CHMOD "${path}" PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
endfunction()

function(tinkerhp_validate_nn_configuration name origin version modules cuda has_library expect_success)
  set(precision MIXED)
  set(fpa ON)
  if(ARGC GREATER 7)
    set(precision "${ARGV7}")
  endif()
  if(ARGC GREATER 8)
    set(fpa "${ARGV8}")
  endif()
  set(link_mode STATIC)
  if(ARGC GREATER 9)
    set(link_mode "${ARGV9}")
  endif()
  set(colvars FALSE)
  if(name MATCHES "^nn-colvars")
    set(colvars TRUE)
  endif()
  set(fixture_dir "${TINKERHP_VALIDATION_DIR}/deephp-fixtures/${name}")
  set(project_dir "${fixture_dir}/deep-hp")
  set(fake_python "${fixture_dir}/python")
  set(fake_uv "${fixture_dir}/uv")
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  file(REMOVE_RECURSE "${fixture_dir}" "${build_dir}")
  file(MAKE_DIRECTORY "${project_dir}")
  file(WRITE "${project_dir}/pyproject.toml" "[project]\nname = 'fake-deep-hp'\n")
  tinkerhp_write_fake_python("${fake_python}" "${version}" "${modules}" "${has_library}")

  if(origin STREQUAL "managed-local")
    file(MAKE_DIRECTORY "${project_dir}/.venv/bin")
    file(COPY_FILE "${fake_python}" "${project_dir}/.venv/bin/python" ONLY_IF_DIFFERENT)
    file(CHMOD "${project_dir}/.venv/bin/python" PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
  elseif(origin STREQUAL "managed-created")
    file(WRITE "${fake_uv}" "#!/bin/sh\nmkdir -p '${project_dir}/.venv/bin'\ncp '${fake_python}' '${project_dir}/.venv/bin/python'\n")
    file(CHMOD "${fake_uv}" PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
  endif()

  set(command
    "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
    -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
    -DBUILD_TESTING=ON
    -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DCMAKE_Fortran_COMPILER=gfortran
    -DTINKERHP_ENABLE_NN=ON
    -DTINKERHP_ENABLE_PARALLEL_SCIENTIFIC_TESTS=OFF
    -DTINKERHP_ENABLE_FPA=${fpa}
    -DTINKERHP_PRECISION=${precision}
    -DTINKERHP_LINK_MODE=${link_mode}
    -DDEEPHP_PROJECT_DIR=${project_dir}
    -DTINKERHP_INTERNAL_VALIDATE_CUDA_VERSION=${cuda}
  )
  if(origin STREQUAL "explicit" OR origin STREQUAL "managed-local")
    list(APPEND command -DDEEPHP_PYTHON_INTERPRETER=${fake_python})
  endif()
  if(origin STREQUAL "managed-created")
    list(APPEND command -DDEEPHP_UV_EXECUTABLE=${fake_uv})
  endif()
  if(colvars)
    list(APPEND command -DTINKERHP_ENABLE_COLVARS=ON)
  endif()
  if(name STREQUAL "nn-composition")
    list(APPEND command
      -DTINKERHP_ENABLE_ORTHO_BOX_ONLY=ON
      -DTINKERHP_ENABLE_NVTX=ON
      -DTINKERHP_ENABLE_NO_MUTATION=ON
    )
  endif()
  execute_process(
    COMMAND ${command}
    RESULT_VARIABLE result
    OUTPUT_VARIABLE configure_output
    ERROR_VARIABLE configure_error
  )
  if(expect_success AND NOT result EQUAL 0)
    message(FATAL_ERROR "${name} configuration failed")
  elseif(NOT expect_success AND result EQUAL 0)
    message(FATAL_ERROR "${name} unexpectedly configured")
  endif()
  if(NOT expect_success)
    if(name STREQUAL "nn-explicit-missing-libpython")
      string(FIND "${configure_error}\n${configure_output}" "does not provide a usable shared libpython" diagnostic_index)
      if(diagnostic_index EQUAL -1)
        message(FATAL_ERROR "${name} did not emit an actionable libpython diagnostic")
      endif()
    endif()
    return()
  endif()

  tinkerhp_read_ctest_file("${build_dir}/CTestTestfile.cmake" tests)
  if(precision STREQUAL "DOUBLE")
    set(precision_tag double)
    set(precision_suffix .gpu)
  elseif(fpa)
    set(precision_tag fpa)
    set(precision_suffix .fpa)
  else()
    set(precision_tag mixed)
    set(precision_suffix .mixed)
  endif()
  set(executable "analyze_nn${precision_suffix}")
  set(binary_suffix "_nn${precision_suffix}")
  if(colvars)
    set(test_variant "nn-colvars-${precision_tag}")
    set(executable "analyze_nn_clv${precision_suffix}")
    set(binary_suffix "_nn_clv${precision_suffix}")
  else()
    set(test_variant "nn-${precision_tag}")
  endif()
  # Shared-core MPI expectations wait for NVHPC 26.1 or newer (ADR 0003).
  if(NOT link_mode STREQUAL "SHARED")
    tinkerhp_assert_nn_mlpot_analyze_registration(
      "${name}" "${tests}" "${build_dir}" "${test_variant}" "${executable}"
      "${precision}" "${fpa}" "${colvars}")
  endif()

  file(READ "${build_dir}/tinkerhp-build-report.txt" report)
  if(link_mode STREQUAL "SHARED")
    string(FIND "${report}" "Link mode: SHARED" link_mode_index)
    if(link_mode_index EQUAL -1)
      message(FATAL_ERROR "${name} did not report SHARED link mode")
    endif()
  endif()
  string(FIND "${report}" "Deep-HP environment origin: ${origin}" origin_index)
  if(origin_index EQUAL -1)
    message(FATAL_ERROR "${name} did not report ${origin}")
  endif()
  string(FIND "${report}" "Deep-HP Python version: ${version}" version_index)
  if(version_index EQUAL -1)
    message(FATAL_ERROR "${name} did not report Python ${version}")
  endif()
  set(expected_python_library "${fake_python}.lib/libpython3.11.so")
  string(FIND "${report}" "Deep-HP shared libpython: ${expected_python_library}" library_report_index)
  if(library_report_index EQUAL -1)
    message(FATAL_ERROR "${name} did not report the resolved shared libpython")
  endif()
  if(origin STREQUAL "managed-created")
    string(REGEX MATCH "^([0-9]+)\\." _cuda_match "${cuda}")
    string(FIND "${report}" "Deep-HP CUDA profile: cuda${CMAKE_MATCH_1}" profile_index)
    if(profile_index EQUAL -1)
      message(FATAL_ERROR "${name} did not report the managed CUDA profile")
    endif()
  endif()
  set(expected_suffix "${binary_suffix}")
  string(FIND "${report}" "Binary suffix: ${expected_suffix}" suffix_index)
  if(suffix_index EQUAL -1)
    message(FATAL_ERROR "${name} did not report suffix ${expected_suffix}")
  endif()
  file(READ "${build_dir}/compile_commands.json" commands)
  string(FIND "${commands}" "-DNN_SUPPORT" nn_index)
  if(nn_index EQUAL -1)
    message(FATAL_ERROR "${name} does not emit NN_SUPPORT")
  endif()
  if(name STREQUAL "nn-composition")
    foreach(definition -DORTHOGONAL_BOX_SHAPE_ONLY -DUSE_NVTX -DTINKER_NO_MUTATE)
      string(FIND "${commands}" "${definition}" definition_index)
      if(definition_index EQUAL -1)
        message(FATAL_ERROR "${name} does not compose ${definition} with NN_SUPPORT")
      endif()
    endforeach()
  endif()
  file(READ "${build_dir}/build.ninja" ninja)
  string(FIND "${ninja}" "mlinterface" plugin_index)
  if(plugin_index EQUAL -1)
    message(FATAL_ERROR "${name} does not generate the CFFI plugin in the build graph")
  endif()
  string(FIND "${ninja}" "build bin/dynamic${expected_suffix}:" executable_index)
  if(executable_index EQUAL -1)
    message(FATAL_ERROR "${name} does not generate the NN dynamic executable link rule")
  endif()
  string(SUBSTRING "${ninja}" ${executable_index} 1200 executable_rule)
  string(FIND "${executable_rule}" "${expected_python_library}" python_library_index)
  string(FIND "${executable_rule}" "${fake_python}.lib" python_rpath_index)
  string(FIND "${executable_rule}" "ORIGIN/../lib" plugin_rpath_index)
  if(python_library_index EQUAL -1 OR python_rpath_index EQUAL -1 OR plugin_rpath_index EQUAL -1)
    message(FATAL_ERROR "${name} does not record executable Python and plugin runtime paths")
  endif()
  string(FIND "${ninja}" "--python-library-dir ${fake_python}.lib" python_library_dir_index)
  if(python_library_dir_index EQUAL -1)
    message(FATAL_ERROR "${name} does not pass the Python runtime path to the plugin builder")
  endif()
  file(READ "${build_dir}/cmake_install.cmake" install_script)
  string(FIND "${install_script}" "bin/dynamic${expected_suffix}" executable_install_index)
  string(FIND "${install_script}" "mlinterface" plugin_install_index)
  if(executable_install_index EQUAL -1 OR plugin_install_index EQUAL -1)
    message(FATAL_ERROR "${name} does not install the NN executable and CFFI plugin")
  endif()
  # The runtime-RPATH probe is a build, so the shared fixture stops before it.
  if(link_mode STREQUAL "SHARED")
    tinkerhp_assert_shared_core_graph("${name}" "${build_dir}" "${colvars}")
    return()
  endif()
  set(probe_install_dir "${build_dir}/runtime-rpath-install")
  file(REMOVE_RECURSE "${probe_install_dir}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}" --build "${build_dir}" --target tinkerhp-deephp-runtime-rpath-probe
    RESULT_VARIABLE probe_build_result
    OUTPUT_VARIABLE probe_build_output
    ERROR_VARIABLE probe_build_error
  )
  if(NOT probe_build_result EQUAL 0)
    message(FATAL_ERROR "${name} runtime-RPATH probe build failed:\n${probe_build_output}\n${probe_build_error}")
  endif()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" --install "${build_dir}" --prefix "${probe_install_dir}" --component tinkerhp-deephp-runtime-rpath-contract
    RESULT_VARIABLE probe_install_result
    OUTPUT_VARIABLE probe_install_output
    ERROR_VARIABLE probe_install_error
  )
  if(NOT probe_install_result EQUAL 0)
    message(FATAL_ERROR "${name} runtime-RPATH probe install failed:\n${probe_install_output}\n${probe_install_error}")
  endif()
  set(installed_probe "${probe_install_dir}/bin/tinkerhp-deephp-runtime-rpath-probe")
  if(NOT EXISTS "${installed_probe}")
    message(FATAL_ERROR "${name} did not install the runtime-RPATH probe")
  endif()
  find_program(readelf_program readelf)
  if(NOT readelf_program)
    message(FATAL_ERROR "${name} cannot inspect the installed ELF runtime-RPATH probe: readelf not found")
  endif()
  execute_process(
    COMMAND "${readelf_program}" -d "${installed_probe}"
    RESULT_VARIABLE readelf_result
    OUTPUT_VARIABLE readelf_output
    ERROR_VARIABLE readelf_error
  )
  if(NOT readelf_result EQUAL 0)
    message(FATAL_ERROR "${name} installed runtime-RPATH probe inspection failed:\n${readelf_error}")
  endif()
  # the linker writes RUNPATH, or RPATH without --enable-new-dtags: both
  # carry the search path
  string(REGEX MATCH "\\((RUNPATH|RPATH)\\)" installed_runpath_tag "${readelf_output}")
  if(installed_runpath_tag)
    set(installed_runpath_index 0)
  else()
    set(installed_runpath_index -1)
  endif()
  string(FIND "${readelf_output}" "ORIGIN/../lib" installed_plugin_rpath_index)
  string(FIND "${readelf_output}" "${fake_python}.lib" installed_python_rpath_index)
  if(installed_runpath_index EQUAL -1 OR installed_plugin_rpath_index EQUAL -1 OR installed_python_rpath_index EQUAL -1)
    message(FATAL_ERROR "${name} installed executable does not retain the NN runtime RUNPATH:\n${readelf_output}")
  endif()
endfunction()

function(tinkerhp_assert_deferred_feature_rejected name feature)
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${TINKERHP_VALIDATION_DIR}/deferred-${name}" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DCMAKE_Fortran_COMPILER=gfortran
      -D${feature}=ON
      RESULT_VARIABLE result
      OUTPUT_VARIABLE stdout
      ERROR_VARIABLE stderr
  )
  if(result EQUAL 0)
    message(FATAL_ERROR "Deferred ${feature} configuration unexpectedly succeeded")
  elseif(NOT "${stdout}\n${stderr}" MATCHES "${feature}=ON is part of the deferred CMake roadmap")
    message(FATAL_ERROR
      "Deferred ${feature} configuration failed without the expected preflight rejection:\n"
      "${stdout}\n${stderr}")
  endif()
endfunction()

function(tinkerhp_assert_invalid_link_mode_rejected)
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${TINKERHP_VALIDATION_DIR}/invalid-link-mode" -G Ninja
      -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
      -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DCMAKE_Fortran_COMPILER=gfortran
      -DTINKERHP_LINK_MODE=MODULE
    RESULT_VARIABLE result
  )
  if(result EQUAL 0)
    message(FATAL_ERROR "Invalid link mode configuration unexpectedly succeeded")
  endif()
endfunction()

function(tinkerhp_assert_testing_mode name override expected)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/${name}")
  file(REMOVE_RECURSE "${build_dir}")
  set(command
    "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
    -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
    -DCMAKE_C_COMPILER=gcc
    -DCMAKE_CXX_COMPILER=g++
    -DCMAKE_Fortran_COMPILER=gfortran
    -DTINKERHP_PRECISION=MIXED
  )
  if(NOT override STREQUAL "")
    list(APPEND command "-DBUILD_TESTING=${override}")
  endif()
  execute_process(COMMAND ${command} RESULT_VARIABLE result)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} configuration failed")
  endif()

  set(test_file "${build_dir}/CTestTestfile.cmake")
  if(expected STREQUAL "ON")
    if(NOT EXISTS "${test_file}")
      message(FATAL_ERROR "${name} did not register CTest tests")
    endif()
    tinkerhp_read_ctest_file("${test_file}" tests)
    tinkerhp_assert_non_nn_test_baseline("${name}" "${tests}")
  elseif(EXISTS "${test_file}")
    message(FATAL_ERROR "${name} unexpectedly registered CTest tests")
  endif()

  file(READ "${build_dir}/build.ninja" ninja)
  string(FIND "${ninja}" "tinkerhp-dynamic-cli-contract" target_index)
  if(expected STREQUAL "ON" AND target_index EQUAL -1)
    message(FATAL_ERROR "${name} did not create the test target")
  elseif(expected STREQUAL "OFF" AND NOT target_index EQUAL -1)
    message(FATAL_ERROR "${name} unexpectedly created the test target")
  endif()
endfunction()

function(tinkerhp_assert_public_test_reconfigure)
  set(build_dir "${TINKERHP_VALIDATION_DIR}/public-test-reconfigure")
  file(REMOVE_RECURSE "${build_dir}")
  set(command
    "${CMAKE_COMMAND}" -S "${TINKERHP_SOURCE_DIR}" -B "${build_dir}" -G Ninja
    -DTINKERHP_INTERNAL_VALIDATE_ONLY=ON
    -DBUILD_TESTING=OFF
    -DCMAKE_C_COMPILER=gcc
    -DCMAKE_CXX_COMPILER=g++
    -DCMAKE_Fortran_COMPILER=gfortran
    -DTINKERHP_PRECISION=MIXED
  )
  execute_process(COMMAND ${command} RESULT_VARIABLE result)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "public test preset initial configuration failed")
  endif()

  list(APPEND command -DBUILD_TESTING=ON)
  execute_process(COMMAND ${command} RESULT_VARIABLE result)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "public test preset reconfiguration failed")
  endif()

  if(NOT EXISTS "${build_dir}/CTestTestfile.cmake")
    message(FATAL_ERROR "public test preset reconfiguration did not enable CTest")
  endif()
  execute_process(
    COMMAND "${CMAKE_CTEST_COMMAND}" --test-dir "${build_dir}" -N
    RESULT_VARIABLE result
    OUTPUT_QUIET
  )
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "public test preset was not usable after reconfiguration")
  endif()
endfunction()

file(READ "${TINKERHP_SOURCE_DIR}/CMakePresets.json" public_presets)
set(presets "${public_presets}")
foreach(name gpu-double gpu-fpa gpu-fpa-colvars gpu-fpa-nn gpu-fpa-nn-make)
  tinkerhp_assert_preset(${name})
endforeach()

tinkerhp_assert_preset_metadata(
  gpu-double "GPU Native Arch double Static Core Ninja" "")
tinkerhp_assert_preset_generator(gpu-double Ninja)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_GPU_ARCHITECTURES native)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_PRECISION DOUBLE)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_ENABLE_FPA ON)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_ENABLE_COLVARS OFF)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_ENABLE_NN OFF)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_ENABLE_PLUMED OFF)
tinkerhp_assert_preset_cache(gpu-double TINKERHP_LINK_MODE STATIC)
tinkerhp_assert_preset_cache(gpu-double BUILD_TESTING OFF)

tinkerhp_assert_preset_metadata(
  gpu-fpa "GPU Native Arch fpa Static Core Ninja" gpu-double)
tinkerhp_assert_preset_cache(gpu-fpa TINKERHP_PRECISION MIXED)
tinkerhp_assert_preset_cache(gpu-fpa TINKERHP_ENABLE_FPA ON)
tinkerhp_assert_preset_metadata(
  gpu-fpa-colvars "GPU Native Arch fpa Colvars Static Core Ninja" gpu-fpa)
tinkerhp_assert_preset_cache(gpu-fpa-colvars TINKERHP_ENABLE_COLVARS ON)
tinkerhp_assert_preset_metadata(
  gpu-all-double "GPU All Arch double Static Core Ninja" gpu-double)
tinkerhp_assert_preset_cache(gpu-all-double TINKERHP_GPU_ARCHITECTURES all)
tinkerhp_assert_preset_metadata(
  gpu-all-fpa "GPU All Arch fpa Static Core Ninja" gpu-fpa)
tinkerhp_assert_preset_cache(gpu-all-fpa TINKERHP_GPU_ARCHITECTURES all)
tinkerhp_assert_preset_metadata(
  gpu-fpa-nn "GPU Native Arch fpa Deep-HP Static Core Ninja" gpu-fpa)
tinkerhp_assert_preset_cache(gpu-fpa-nn TINKERHP_ENABLE_NN ON)
tinkerhp_assert_preset_metadata(
  gpu-fpa-nn-make "GPU Native Arch fpa Deep-HP Static Core Makefile" gpu-fpa-nn)
tinkerhp_assert_preset_generator(gpu-fpa-nn-make "Unix Makefiles")

tinkerhp_assert_shared_preset(gpu-all-double-shared double gpu-all-double)
tinkerhp_assert_shared_preset(gpu-all-fpa-shared fpa gpu-all-fpa)
foreach(name gpu-fpa-shared gpu-fpa-shared-colvars gpu-fpa-nn-colvars)
  foreach(kind configurePresets buildPresets testPresets)
    tinkerhp_assert_preset_absent(${name} ${kind})
  endforeach()
endforeach()
foreach(kind configurePresets buildPresets testPresets)
  tinkerhp_assert_no_preset_prefix(gpu-sm75- ${kind})
endforeach()

file(READ "${TINKERHP_SOURCE_DIR}/CMakeUserPresets.json" presets)
foreach(name
    sm75-fpa-colvars-nn
    sm75-double-colvars-make
    all-fpa-colvars-nn
    all-double-colvars-make
    all-fpa-colvars-nn-shared)
  tinkerhp_assert_preset(${name})
  tinkerhp_assert_user_preset_chain(${name})
  tinkerhp_assert_preset_binary_dir(${name})
  tinkerhp_assert_preset_cache(${name} BUILD_TESTING ON)
endforeach()
tinkerhp_assert_preset_inherits(sm75-double-colvars-make gpu-double-colvars-make)
tinkerhp_assert_preset_inherits(all-double-colvars-make gpu-all-double-colvars-make)
tinkerhp_assert_preset_inherits(all-fpa-colvars-nn-shared gpu-all-fpa-shared)
tinkerhp_assert_user_preset_effective_cache(all-fpa-colvars-nn-shared TINKERHP_LINK_MODE SHARED)
tinkerhp_assert_user_preset_effective_cache(all-fpa-colvars-nn-shared TINKERHP_ENABLE_COLVARS ON)
tinkerhp_assert_user_preset_effective_cache(all-fpa-colvars-nn-shared TINKERHP_ENABLE_NN ON)

tinkerhp_assert_testing_mode(testing-default-off "" OFF)
tinkerhp_assert_testing_mode(testing-explicit-on ON ON)
tinkerhp_assert_public_test_reconfigure()

tinkerhp_validate_configuration(double DOUBLE STATIC ON OFF OFF OFF OFF .gpu "" USE_DETERMINISTIC_REDUCTION)
tinkerhp_validate_configuration(mixed-fpa MIXED STATIC ON ON OFF OFF OFF .fpa ORTHOGONAL_BOX_SHAPE_ONLY "")
tinkerhp_validate_configuration(mixed-fpa-no-ortho MIXED STATIC ON OFF OFF OFF OFF .fpa USE_DETERMINISTIC_REDUCTION ORTHOGONAL_BOX_SHAPE_ONLY)
tinkerhp_validate_configuration(mixed MIXED STATIC OFF OFF OFF OFF OFF .mixed -DMIXED USE_DETERMINISTIC_REDUCTION)
tinkerhp_validate_configuration(mixed-fpa-colvars MIXED STATIC ON OFF ON OFF OFF _clv.fpa USE_DETERMINISTIC_REDUCTION "")
tinkerhp_validate_configuration(mixed-fpa-nvtx-no-mutation MIXED STATIC ON OFF OFF ON ON .fpa -DUSE_NVTX "")
tinkerhp_validate_configuration(double-shared DOUBLE SHARED ON OFF OFF OFF OFF .gpu "" USE_DETERMINISTIC_REDUCTION)
tinkerhp_validate_configuration(double-shared-colvars DOUBLE SHARED ON OFF ON OFF OFF _clv.gpu "" USE_DETERMINISTIC_REDUCTION)
tinkerhp_validate_configuration(mixed-fpa-shared MIXED SHARED ON OFF OFF OFF OFF .fpa USE_DETERMINISTIC_REDUCTION "")
tinkerhp_validate_configuration(mixed-fpa-shared-colvars MIXED SHARED ON OFF ON OFF OFF _clv.fpa USE_DETERMINISTIC_REDUCTION "")
tinkerhp_assert_acceptance_registration(acceptance-shared SHARED MIXED ON ON 86 _clv.fpa)
tinkerhp_assert_acceptance_registration(acceptance-static STATIC DOUBLE OFF OFF 80 .gpu)
tinkerhp_assert_parallel_scientific_registration(parallel-scientific-double DOUBLE)
tinkerhp_assert_parallel_scientific_registration(parallel-scientific-mixed MIXED)
tinkerhp_assert_parallel_bench6_fpa_registration(parallel-bench6-fpa-enabled ON ON TRUE)
tinkerhp_assert_parallel_bench6_fpa_registration(parallel-bench6-fpa-disabled OFF ON FALSE)
tinkerhp_assert_parallel_bench6_fpa_registration(parallel-bench6-option-disabled ON OFF FALSE)
tinkerhp_assert_bench6_scientific_registration(
  bench6-double DOUBLE OFF tinkerhp-scientific-dynamic-bench6-double
  bench6_r.double.dyn.ref)
tinkerhp_assert_bench6_scientific_registration(
  bench6-fpa MIXED ON tinkerhp-scientific-dynamic-bench6-fpa
  bench6_r.fpa.dyn.ref)
tinkerhp_assert_bench6_scientific_registration(bench6-mixed-no-fpa MIXED OFF "" "")
tinkerhp_assert_dhfr_b_scientific_registration(
  dhfr-b-double DOUBLE tinkerhp-scientific-dynamic-dhfr-b-double
  dhfr2dyn_B.double.dyn.ref)
tinkerhp_assert_dhfr_b_scientific_registration(dhfr-b-mixed MIXED "" "")
tinkerhp_assert_performance_registration(
  performance-fpa-enabled MIXED ON ON tinkerhp-performance-dynamic-dhfr-b-fpa)
tinkerhp_assert_performance_registration(performance-option-disabled MIXED ON OFF "")
tinkerhp_assert_performance_registration(performance-no-fpa MIXED OFF ON "")
tinkerhp_assert_performance_registration(performance-double DOUBLE ON ON "")
tinkerhp_assert_watersmall_scientific_registration(
  watersmall-double DOUBLE tinkerhp-scientific-dynamic-watersmall-amoebap-double
  watersmall_amoebap.double.dyn.ref)
tinkerhp_assert_watersmall_scientific_registration(watersmall-mixed MIXED "" "")
tinkerhp_assert_pimd_watersmall_scientific_registration(
  pimd-watersmall-double DOUBLE OFF OFF 1
  300)
tinkerhp_assert_pimd_watersmall_scientific_registration(
  pimd-watersmall-fpa MIXED ON OFF 1
  300)
tinkerhp_assert_pimd_watersmall_scientific_registration(
  pimd-watersmall-mixed-no-fpa MIXED OFF OFF 1
  300)
tinkerhp_assert_pimd_watersmall_scientific_registration(
  pimd-watersmall-parallel-mixed-no-fpa MIXED OFF ON 2
  300)
tinkerhp_assert_pimd_watersmall_scientific_registration(
  pimd-watersmall-parallel-fpa MIXED ON ON 2
  300)
tinkerhp_assert_pimd_double_layout_registration(pimd-layout-option-disabled DOUBLE OFF FALSE)
tinkerhp_assert_pimd_double_layout_registration(pimd-layout-double-enabled DOUBLE ON TRUE)
tinkerhp_assert_pimd_double_layout_registration(pimd-layout-mixed-excluded MIXED ON FALSE)
tinkerhp_assert_pimd_fpa_layout_registration(pimd-fpa-layout-option-disabled ON ON OFF FALSE)
tinkerhp_assert_pimd_fpa_layout_registration(pimd-fpa-layout-enabled ON ON ON TRUE)
tinkerhp_assert_pimd_fpa_layout_registration(pimd-fpa-layout-no-fpa OFF ON ON FALSE)
tinkerhp_assert_pimd_fpa_layout_registration(pimd-fpa-layout-no-colvars ON OFF ON FALSE)
tinkerhp_assert_pimd_piqtb_functional_registration()
tinkerhp_assert_analyze_beads_watersmall_functional_registration(
  analyze-beads-watersmall-double DOUBLE OFF 1)
tinkerhp_assert_analyze_beads_watersmall_functional_registration(
  analyze-beads-watersmall-fpa MIXED ON 1)
tinkerhp_assert_analyze_beads_watersmall_functional_registration(
  analyze-beads-watersmall-mixed-no-fpa MIXED OFF 0)
tinkerhp_assert_iceii_minimize_scientific_registration(
  iceii-minimize-double DOUBLE tinkerhp-scientific-minimize-iceii-double
  iceII-large-amoeba_b.double.min.ref)
tinkerhp_assert_iceii_minimize_scientific_registration(iceii-minimize-mixed MIXED "" "")
tinkerhp_assert_dhfr_analyze_registration(
  dhfr-analyze-double-parallel DOUBLE OFF ON
  tinkerhp-scientific-analyze-dhfr-double-sequential
  tinkerhp-parallel-scientific-analyze-dhfr-double)
tinkerhp_assert_dhfr_analyze_registration(
  dhfr-analyze-double-opt-out DOUBLE OFF OFF
  tinkerhp-scientific-analyze-dhfr-double-sequential "")
tinkerhp_assert_dhfr_analyze_registration(
  dhfr-analyze-fpa-parallel MIXED ON ON
  tinkerhp-scientific-analyze-dhfr-fpa-sequential
  tinkerhp-parallel-scientific-analyze-dhfr-fpa)
tinkerhp_assert_dhfr_analyze_registration(
  dhfr-analyze-fpa-opt-out MIXED ON OFF
  tinkerhp-scientific-analyze-dhfr-fpa-sequential "")
tinkerhp_assert_dhfr_analyze_registration(
  dhfr-analyze-mixed-no-fpa MIXED OFF ON "" "")
tinkerhp_assert_watersmall_minimize_registration(
  watersmall-minimize-double-default DOUBLE OFF OFF
  tinkerhp-scientific-minimize-watersmall-double "")
tinkerhp_assert_watersmall_minimize_registration(
  watersmall-minimize-double-parallel DOUBLE OFF ON
  tinkerhp-scientific-minimize-watersmall-double
  tinkerhp-parallel-scientific-minimize-watersmall-double)
tinkerhp_assert_watersmall_minimize_registration(
  watersmall-minimize-fpa-default MIXED ON OFF
  tinkerhp-scientific-minimize-watersmall-fpa "")
tinkerhp_assert_watersmall_minimize_registration(
  watersmall-minimize-fpa-parallel MIXED ON ON
  tinkerhp-scientific-minimize-watersmall-fpa
  tinkerhp-parallel-scientific-minimize-watersmall-fpa)
tinkerhp_assert_watersmall_minimize_registration(
  watersmall-minimize-mixed-no-fpa MIXED OFF ON "" "")
tinkerhp_assert_fortran_makefile_preprocess_definitions()
tinkerhp_assert_nvhpc_makefile_fortran_launcher()
tinkerhp_assert_makefile_conditional_module_dependencies()
tinkerhp_assert_compatibility_make_source_classification()
tinkerhp_assert_compatibility_make_submodule_dependencies()
tinkerhp_validate_nn_configuration(nn-managed-local managed-local 3.12.13 0 12.5 TRUE TRUE)
tinkerhp_validate_nn_configuration(nn-explicit explicit 3.12.13 0 12.5 TRUE TRUE)
tinkerhp_validate_nn_configuration(nn-created-cuda12 managed-created 3.12.13 0 12.5 TRUE TRUE)
tinkerhp_validate_nn_configuration(nn-created-cuda13 managed-created 3.12.13 0 13.1 TRUE FALSE)
tinkerhp_validate_nn_configuration(nn-colvars explicit 3.12.13 0 12.5 TRUE TRUE)
tinkerhp_validate_nn_configuration(nn-colvars-shared explicit 3.12.13 0 12.5 TRUE TRUE MIXED ON SHARED)
tinkerhp_validate_nn_configuration(nn-composition explicit 3.12.13 0 12.5 TRUE TRUE)
tinkerhp_validate_nn_configuration(nn-double-registration explicit 3.12.13 0 12.5 TRUE TRUE DOUBLE ON)
tinkerhp_validate_nn_configuration(nn-mixed-no-fpa-registration explicit 3.12.13 0 12.5 TRUE TRUE MIXED OFF)
tinkerhp_validate_nn_configuration(nn-managed-wrong-version managed-local 3.10.14 0 12.5 TRUE FALSE)
tinkerhp_validate_nn_configuration(nn-explicit-missing-module explicit 3.12.13 1 12.5 TRUE FALSE)
tinkerhp_validate_nn_configuration(nn-created-unsupported-cuda managed-created 3.12.13 0 11.8 TRUE FALSE)
tinkerhp_validate_nn_configuration(nn-explicit-missing-libpython explicit 3.12.13 0 12.5 FALSE FALSE)
tinkerhp_assert_no_nn_mlpot_analyze_registration(
  no-nn-colvars-analyze-registration
  "${TINKERHP_VALIDATION_DIR}/no-nn-colvars-analyze-registration" ON)
tinkerhp_assert_deferred_feature_rejected(openmp TINKERHP_ENABLE_OPENMP)
tinkerhp_assert_deferred_feature_rejected(nvshmem TINKERHP_ENABLE_NVSHMEM)
tinkerhp_assert_invalid_link_mode_rejected()

# CMake must receive definitions for the preprocessing scan, but compilation of
# the generated *-pp.f90 file must not invoke CPP again.
tinkerhp_assert_fortran_ninja_preprocess_definitions(mixed-fpa
  "source/newinduce_pme.gpu.f90" -DMIXED -DUSE_DETERMINISTIC_REDUCTION -DORTHOGONAL_BOX_SHAPE_ONLY)
tinkerhp_assert_fortran_ninja_preprocess_definitions(mixed-fpa
  "src/fft_cufft.f90" -DOVERWRITE)
tinkerhp_assert_fortran_ninja_preprocess_definitions(mixed-fpa-colvars
  "source/newinduce_pme.gpu.f90" -DMIXED -DUSE_DETERMINISTIC_REDUCTION -DCOLVARS -DCOLVARS_MPI -DCOLVARS_TCL)
tinkerhp_assert_fortran_ninja_preprocess_definitions_absent(mixed-fpa
  "src/fft_cufft.f90" -D_OPENACC)
tinkerhp_assert_fortran_ninja_preprocess_definitions_absent(mixed-fpa-shared-colvars
  "source/empole1.gpu.f90" -D_OPENACC)
tinkerhp_assert_fortran_ninja_preprocess_definitions_absent(mixed-fpa-shared-colvars
  "source/echarge.cu.f90" -D_CUDA)
tinkerhp_assert_fortran_ninja_preprocess_definitions(mixed-fpa-nvtx-no-mutation
  "source/newinduce_pme.gpu.f90" -DMIXED -DUSE_DETERMINISTIC_REDUCTION -DUSE_NVTX -DTINKER_NO_MUTATE)

file(READ "${TINKERHP_VALIDATION_DIR}/mixed-fpa-nvtx-no-mutation/build.ninja" nvtx_ninja)
string(FIND "${nvtx_ninja}" "-lnvToolsExt" nvtx_link_index)
if(nvtx_link_index EQUAL -1)
  message(FATAL_ERROR "NVTX configuration does not link nvToolsExt")
endif()

file(READ "${TINKERHP_VALIDATION_DIR}/mixed-fpa/compile_commands.json" ortho_commands)
file(READ "${TINKERHP_VALIDATION_DIR}/mixed-fpa-no-ortho/compile_commands.json" plain_commands)
string(REPLACE "${TINKERHP_VALIDATION_DIR}/mixed-fpa" "<build>" ortho_commands "${ortho_commands}")
string(REPLACE "${TINKERHP_VALIDATION_DIR}/mixed-fpa-no-ortho" "<build>" plain_commands "${plain_commands}")
string(REPLACE "-DORTHOGONAL_BOX_SHAPE_ONLY " "" ortho_commands "${ortho_commands}")
if(NOT ortho_commands STREQUAL plain_commands)
  message(FATAL_ERROR
    "Orthogonal-box-only mode changed compilation beyond ORTHOGONAL_BOX_SHAPE_ONLY."
  )
endif()

# Test taxonomy: every maintained registration carries scope, claim, and method
# labels, and representative registrations carry their exact expected labels.
# The six fixtures cover the DOUBLE and MIXED configurations with and without
# Colvars. FPA is enabled only in the MIXED fixtures, which hold every FPA-gated
# registration. NN is enabled in all six, so the ML-only Analyze variants are
# covered.
tinkerhp_assert_test_taxonomy(taxonomy-double DOUBLE OFF ON ON)
tinkerhp_assert_test_taxonomy(taxonomy-double-no-colvars DOUBLE OFF OFF ON)
tinkerhp_assert_test_taxonomy(taxonomy-mixed-fpa MIXED ON ON ON)
tinkerhp_assert_test_taxonomy(taxonomy-mixed-fpa-no-colvars MIXED ON OFF ON)
tinkerhp_assert_test_taxonomy(taxonomy-mixed MIXED OFF ON ON)
tinkerhp_assert_test_taxonomy(taxonomy-mixed-no-colvars MIXED OFF OFF ON)
tinkerhp_assert_representative_test_labels(tinkerhp-runtime-refactor-oracle-contract
  "scope:unit;claim:functional;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-cmake-configuration-contract
  "scope:static;claim:functional;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-scientific-dynamic-dhfr-b-double
  "scope:integration;claim:functional;claim:numerical-regression;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-scientific-pimd-watersmall-double
  "scope:integration;claim:functional;claim:scientific-result;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-scientific-minimize-iceii-double
  "scope:integration;claim:functional;claim:numerical-regression;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-parallel-scientific-analyze-dhfr-double
  "scope:integration;claim:functional;claim:numerical-regression;method:differential")
tinkerhp_assert_representative_test_labels(tinkerhp-parallel-scientific-dynamic-layout-verlet-double
  "scope:integration;claim:functional;claim:numerical-regression;method:differential")
tinkerhp_assert_representative_test_labels(tinkerhp-parallel-scientific-dynamic-layout-montecarlo-fpa
  "scope:integration;claim:functional;claim:numerical-regression;method:differential")
tinkerhp_assert_representative_test_labels(tinkerhp-functional-analyze-mlpot-only-watersmall-nn-double-one-rank
  "scope:integration;claim:functional;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-functional-analyze-mlpot-only-watersmall-nn-double-two-ranks
  "scope:integration;claim:functional;claim:numerical-regression;method:differential")
tinkerhp_assert_representative_test_labels(tinkerhp-functional-pibar-invalid-mode-double
  "scope:integration;claim:functional;method:failure-robustness")
tinkerhp_assert_representative_test_labels(tinkerhp-colvars-runtime-failure-1
  "scope:integration;claim:functional;method:failure-robustness")
tinkerhp_assert_representative_test_labels(tinkerhp-colvars-harmonic-triclinic
  "scope:integration;claim:functional;claim:numerical-regression;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-performance-dynamic-dhfr-b-fpa
  "performance;scope:integration;claim:functional;claim:performance;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-functional-pimd-restart-missing-double
  "scope:integration;claim:functional;method:failure-robustness")
tinkerhp_assert_representative_test_labels(tinkerhp-dynamic-cli-contract
  "scope:integration;claim:functional;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-pimd-dcd-contract
  "scope:integration;claim:functional;method:conformance")
tinkerhp_assert_representative_test_labels(tinkerhp-acceptance
  "scope:integration;claim:functional;method:conformance")
