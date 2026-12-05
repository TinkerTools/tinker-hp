set(COLVARS_HOME "${CMAKE_SOURCE_DIR}/colvars" CACHE PATH
  "Colvars directory (sources in its src subdirectory) used when TINKERHP_ENABLE_COLVARS is enabled."
)
set(TCL_HOME "" CACHE PATH
  "Optional TCL installation prefix used when TINKERHP_ENABLE_COLVARS is enabled."
)
set(TINKERHP_MPIRUN "" CACHE FILEPATH
  "Optional MPI launcher used to detect the OpenMPI C++ compatibility library."
)

function(tinkerhp_detect_colvars_mpi_cxx_library)
  set(_tinkerhp_mpirun "${TINKERHP_MPIRUN}")
  if(_tinkerhp_mpirun STREQUAL "")
    get_filename_component(_tinkerhp_mpi_wrapper_dir "${CMAKE_Fortran_COMPILER}" DIRECTORY)
    unset(_tinkerhp_mpirun)
    unset(_tinkerhp_mpirun CACHE)
    find_program(_tinkerhp_mpirun
      NAMES mpirun
      HINTS "${_tinkerhp_mpi_wrapper_dir}"
      NO_DEFAULT_PATH
    )
  endif()

  set(_tinkerhp_mpi_version "")
  set(_tinkerhp_mpi_cxx_library "")
  if(_tinkerhp_mpirun)
    execute_process(
      COMMAND "${_tinkerhp_mpirun}" --version
      RESULT_VARIABLE _tinkerhp_mpirun_result
      OUTPUT_VARIABLE _tinkerhp_mpirun_stdout
      ERROR_VARIABLE _tinkerhp_mpirun_stderr
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_STRIP_TRAILING_WHITESPACE
    )
    if(_tinkerhp_mpirun_result EQUAL 0)
      set(_tinkerhp_mpirun_output "${_tinkerhp_mpirun_stdout}\n${_tinkerhp_mpirun_stderr}")
      string(REGEX MATCH "mpirun \\(Open MPI\\) ([0-9]+\\.[0-9]+\\.[0-9]+)" _tinkerhp_openmpi_match "${_tinkerhp_mpirun_output}")
      if(_tinkerhp_openmpi_match)
        set(_tinkerhp_mpi_version "${CMAKE_MATCH_1}")
        if(_tinkerhp_mpi_version VERSION_GREATER_EQUAL "3.0" AND _tinkerhp_mpi_version VERSION_LESS "4.0")
          get_filename_component(_tinkerhp_mpirun_realpath "${_tinkerhp_mpirun}" REALPATH)
          get_filename_component(_tinkerhp_mpi_bin_dir "${_tinkerhp_mpirun_realpath}" DIRECTORY)
          get_filename_component(_tinkerhp_mpi_prefix "${_tinkerhp_mpi_bin_dir}" DIRECTORY)
          unset(_tinkerhp_mpi_cxx_library)
          unset(_tinkerhp_mpi_cxx_library CACHE)
          find_library(_tinkerhp_mpi_cxx_library
            NAMES mpi_cxx
            PATHS
              "${_tinkerhp_mpi_prefix}/lib"
              "${_tinkerhp_mpi_prefix}/lib64"
            NO_DEFAULT_PATH
          )
        endif()
      endif()
    endif()
  endif()

  set(TINKERHP_COLVARS_MPI_VERSION "${_tinkerhp_mpi_version}" CACHE STRING
    "OpenMPI version detected for the Colvars link." FORCE
  )
  set(TINKERHP_COLVARS_MPI_CXX_LIBRARY "${_tinkerhp_mpi_cxx_library}" CACHE FILEPATH
    "OpenMPI C++ compatibility library used by the Colvars-enabled link." FORCE
  )
endfunction()

function(tinkerhp_configure_colvars)
  if(NOT TINKERHP_ENABLE_COLVARS)
    set(TINKERHP_COLVARS_TCL_INCLUDE_DIR "" CACHE PATH
      "TCL headers used by the Colvars-enabled Tinker-HP build." FORCE
    )
    set(TINKERHP_COLVARS_TCL_LIBRARY "" CACHE FILEPATH
      "TCL library used by the Colvars-enabled Tinker-HP link." FORCE
    )
    set(TINKERHP_COLVARS_MPI_VERSION "" CACHE STRING
      "OpenMPI version detected for the Colvars link." FORCE
    )
    set(TINKERHP_COLVARS_MPI_CXX_LIBRARY "" CACHE FILEPATH
      "OpenMPI C++ compatibility library used by the Colvars-enabled link." FORCE
    )
    return()
  endif()

  if(NOT EXISTS "${COLVARS_HOME}/src/colvarmodule.cpp")
    message(FATAL_ERROR
      "COLVARS_HOME=${COLVARS_HOME} does not contain the Colvars sources (src/colvarmodule.cpp)."
    )
  endif()

  # Re-evaluate the library when a user switches between bundled and external Tcl.
  unset(_tinkerhp_tcl_library CACHE)
  if(TCL_HOME STREQUAL "")
    set(_tinkerhp_tcl_include_dir "${CMAKE_SOURCE_DIR}/tcl8.6.13/generic")
    find_library(_tinkerhp_tcl_library NAMES tcl8.6 tcl)
  else()
    set(_tinkerhp_tcl_include_dir "${TCL_HOME}/include")
    find_library(_tinkerhp_tcl_library
      NAMES tcl8.6 tcl
      PATHS
        "${TCL_HOME}/lib"
        "${TCL_HOME}/lib64"
      NO_DEFAULT_PATH
    )
  endif()

  if(NOT EXISTS "${_tinkerhp_tcl_include_dir}/tcl.h")
    message(FATAL_ERROR
      "TCL header not found: configure with -DTCL_HOME=/path/to/tcl or provide ${CMAKE_SOURCE_DIR}/tcl8.6.13/generic/tcl.h"
    )
  endif()

  if(NOT _tinkerhp_tcl_library)
    message(FATAL_ERROR
      "TCL NOT FIND: install libtcl8.6 or configure with -DTCL_HOME=/path/to/tcl"
    )
  endif()

  set(TINKERHP_COLVARS_TCL_LIBRARY "${_tinkerhp_tcl_library}" CACHE FILEPATH
    "TCL library used by the Colvars-enabled Tinker-HP link." FORCE
  )
  set(TINKERHP_COLVARS_TCL_INCLUDE_DIR "${_tinkerhp_tcl_include_dir}" CACHE PATH
    "TCL headers used by the Colvars-enabled Tinker-HP build." FORCE
  )
  tinkerhp_detect_colvars_mpi_cxx_library()

  # Colvars is a static library of this build tree, compiled with the host
  # C++ flags passed by the caller; the proxy (source/colvarproxy_tinkerhp.cpp)
  # is part of tinkerhp_cxx.
  file(GLOB _tinkerhp_colvars_sources CONFIGURE_DEPENDS "${COLVARS_HOME}/src/*.cpp")
  # Colvars needs C++17 (if constexpr), whatever the standard of the other
  # host sources; MPI is used through its C interface only.
  set(_tinkerhp_colvars_cxx_flags ${ARGV})
  list(FILTER _tinkerhp_colvars_cxx_flags EXCLUDE REGEX "^-std=")
  add_library(tinkerhp_colvars STATIC ${_tinkerhp_colvars_sources})
  target_compile_options(tinkerhp_colvars PRIVATE ${_tinkerhp_colvars_cxx_flags} -std=c++17)
  target_compile_definitions(tinkerhp_colvars PRIVATE
    COLVARS_TCL COLVARS_MPI OMPI_SKIP_MPICXX MPICH_SKIP_MPICXX
  )
  target_include_directories(tinkerhp_colvars PRIVATE
    "${COLVARS_HOME}/src"
    "${TINKERHP_COLVARS_TCL_INCLUDE_DIR}"
  )
  if(TINKERHP_LINK_MODE STREQUAL "SHARED")
    set_target_properties(tinkerhp_colvars PROPERTIES POSITION_INDEPENDENT_CODE ON)
  endif()

  add_library(tinkerhp_colvars_link INTERFACE)
  set(_tinkerhp_colvars_link_libraries
    tinkerhp_colvars
    "${TINKERHP_COLVARS_TCL_LIBRARY}"
  )
  if(TINKERHP_COLVARS_MPI_CXX_LIBRARY)
    list(APPEND _tinkerhp_colvars_link_libraries "${TINKERHP_COLVARS_MPI_CXX_LIBRARY}")
  endif()
  target_link_libraries(tinkerhp_colvars_link INTERFACE
    ${_tinkerhp_colvars_link_libraries}
  )
endfunction()
