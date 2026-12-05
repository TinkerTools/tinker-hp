set(PLUMED_SOURCE_HOME "${CMAKE_SOURCE_DIR}/plumed2" CACHE PATH
  "PLUMED source directory; CMake configures and builds a copy of it in the build tree."
)
set(PLUMED_HOME "${CMAKE_BINARY_DIR}/plumed" CACHE PATH
  "PLUMED installation prefix used when TINKERHP_ENABLE_PLUMED is enabled."
)
set(PLUMED_MAKE "make" CACHE STRING
  "Make command used to build the external PLUMED installation."
)

function(tinkerhp_configure_plumed)
  if(NOT TINKERHP_ENABLE_PLUMED)
    set(TINKERHP_PLUMED_LIBRARY "" CACHE FILEPATH
      "Installed PLUMED library used by the Tinker-HP link." FORCE
    )
    set(TINKERHP_PLUMED_KERNEL_LIBRARY "" CACHE FILEPATH
      "Installed PLUMED kernel library used by the Tinker-HP link." FORCE
    )
    return()
  endif()

  if(NOT EXISTS "${PLUMED_SOURCE_HOME}/configure")
    message(FATAL_ERROR
      "PLUMED_SOURCE_HOME=${PLUMED_SOURCE_HOME} does not contain the required configure script."
    )
  endif()

  # PLUMED only builds in its own directory, and its configure writes
  # Makefile.conf and sourceme.sh there. Both are tracked in plumed2/ (the
  # Makefile build points Makefile.conf to Makefile.conf.nvhpc), so the
  # sources are copied to the build tree, and PLUMED is configured and built
  # in that copy. In a git work tree, only the files git does not ignore are
  # copied, which leaves out the in-place products of the Makefile build;
  # elsewhere (an unpacked release), every file is. The configure outputs
  # are not copied, so that a later copy keeps the configured ones.
  # file(COPY) preserves timestamps and skips unchanged files, so make only
  # rebuilds what changed in plumed2/.
  find_package(Git QUIET)
  set(_tinkerhp_plumed_listed_by_git FALSE)
  if(GIT_FOUND)
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" -c core.quotePath=off
        ls-files --cached --others --exclude-standard
      WORKING_DIRECTORY "${PLUMED_SOURCE_HOME}"
      RESULT_VARIABLE _tinkerhp_plumed_ls_result
      OUTPUT_VARIABLE _tinkerhp_plumed_sources
      ERROR_VARIABLE _tinkerhp_plumed_ls_stderr
    )
    if(_tinkerhp_plumed_ls_result EQUAL 0)
      set(_tinkerhp_plumed_listed_by_git TRUE)
    endif()
  endif()
  if(_tinkerhp_plumed_listed_by_git)
    string(REPLACE "\n" ";" _tinkerhp_plumed_sources "${_tinkerhp_plumed_sources}")
  else()
    message(WARNING
      "git cannot list the sources of PLUMED_SOURCE_HOME=${PLUMED_SOURCE_HOME}, "
      "so every file there is copied to the build tree, including the products "
      "of an earlier in-place build. ${_tinkerhp_plumed_ls_stderr}")
    file(GLOB_RECURSE _tinkerhp_plumed_sources LIST_DIRECTORIES false
      RELATIVE "${PLUMED_SOURCE_HOME}" "${PLUMED_SOURCE_HOME}/*")
  endif()
  # The files PLUMED's configure writes; the configuration validation checks
  # the same list in plumed2/.
  list(REMOVE_ITEM _tinkerhp_plumed_sources "" Makefile.conf sourceme.sh stamp-h
    config.status config.log configure-args)
  set(_tinkerhp_plumed_build_dir "${CMAKE_BINARY_DIR}/plumed2")
  set(_tinkerhp_plumed_copied "")
  foreach(_tinkerhp_plumed_source IN LISTS _tinkerhp_plumed_sources)
    # git still lists a tracked file deleted from the work tree.
    if(EXISTS "${PLUMED_SOURCE_HOME}/${_tinkerhp_plumed_source}")
      get_filename_component(_tinkerhp_plumed_dir "${_tinkerhp_plumed_source}" DIRECTORY)
      file(COPY "${PLUMED_SOURCE_HOME}/${_tinkerhp_plumed_source}"
        DESTINATION "${_tinkerhp_plumed_build_dir}/${_tinkerhp_plumed_dir}")
      list(APPEND _tinkerhp_plumed_copied "${PLUMED_SOURCE_HOME}/${_tinkerhp_plumed_source}")
    endif()
  endforeach()
  set_property(DIRECTORY "${CMAKE_SOURCE_DIR}" APPEND PROPERTY
    CMAKE_CONFIGURE_DEPENDS ${_tinkerhp_plumed_copied})

  # PLUMED's configure rewrites Makefile.conf, which rebuilds the whole of
  # PLUMED, so it is only run again when its arguments changed: they are
  # kept in configure-args after a successful configure.
  set(_tinkerhp_plumed_args
    "--prefix=${PLUMED_HOME}"
    "FC=${CMAKE_Fortran_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    "CC=${CMAKE_C_COMPILER}"
  )
  string(JOIN " " _tinkerhp_plumed_args_text ${_tinkerhp_plumed_args})
  set(_tinkerhp_plumed_args_file "${_tinkerhp_plumed_build_dir}/configure-args")
  set(_tinkerhp_plumed_previous_args "")
  if(EXISTS "${_tinkerhp_plumed_args_file}")
    file(READ "${_tinkerhp_plumed_args_file}" _tinkerhp_plumed_previous_args)
  endif()
  if(EXISTS "${_tinkerhp_plumed_build_dir}/config.status"
     AND _tinkerhp_plumed_previous_args STREQUAL _tinkerhp_plumed_args_text)
    message(STATUS "PLUMED in ${_tinkerhp_plumed_build_dir} is already configured with ${_tinkerhp_plumed_args_text}")
  else()
    message(STATUS "Configuring external PLUMED in ${_tinkerhp_plumed_build_dir}")
    file(REMOVE "${_tinkerhp_plumed_args_file}")
    execute_process(
      COMMAND "${_tinkerhp_plumed_build_dir}/configure" ${_tinkerhp_plumed_args}
      WORKING_DIRECTORY "${_tinkerhp_plumed_build_dir}"
      RESULT_VARIABLE _tinkerhp_plumed_configure_result
      OUTPUT_VARIABLE _tinkerhp_plumed_configure_stdout
      ERROR_VARIABLE _tinkerhp_plumed_configure_stderr
    )
    if(NOT _tinkerhp_plumed_configure_result EQUAL 0)
      message(FATAL_ERROR
        "PLUMED configure failed in ${_tinkerhp_plumed_build_dir} (exit ${_tinkerhp_plumed_configure_result}).\n"
        "stdout:\n${_tinkerhp_plumed_configure_stdout}\n"
        "stderr:\n${_tinkerhp_plumed_configure_stderr}"
      )
    endif()
    file(WRITE "${_tinkerhp_plumed_args_file}" "${_tinkerhp_plumed_args_text}")
  endif()

  set(_tinkerhp_plumed_library "${PLUMED_HOME}/lib/libplumed.so")
  set(_tinkerhp_plumed_kernel_library "${PLUMED_HOME}/lib/libplumedKernel.so")
  set(TINKERHP_PLUMED_LIBRARY "${_tinkerhp_plumed_library}" CACHE FILEPATH
    "Installed PLUMED library used by the Tinker-HP link." FORCE
  )
  set(TINKERHP_PLUMED_KERNEL_LIBRARY "${_tinkerhp_plumed_kernel_library}" CACHE FILEPATH
    "Installed PLUMED kernel library used by the Tinker-HP link." FORCE
  )

  add_custom_target(tinkerhp_plumed
    BYPRODUCTS
      "${_tinkerhp_plumed_library}"
      "${_tinkerhp_plumed_kernel_library}"
    COMMAND "${PLUMED_MAKE}" -f Makefile.conf -f MakeInstall.mk install VERBOSE=1
    WORKING_DIRECTORY "${_tinkerhp_plumed_build_dir}"
    VERBATIM
    USES_TERMINAL
  )

  add_custom_target(tinkerhp_plumed_clean
    COMMAND "${PLUMED_MAKE}" -f Makefile.conf -f MakeInstall.mk clean
    WORKING_DIRECTORY "${_tinkerhp_plumed_build_dir}"
    VERBATIM
    USES_TERMINAL
  )

  add_library(tinkerhp_plumed_link INTERFACE)
  add_dependencies(tinkerhp_plumed_link tinkerhp_plumed)
  target_link_libraries(tinkerhp_plumed_link INTERFACE
    "${_tinkerhp_plumed_library}"
    "${_tinkerhp_plumed_kernel_library}"
  )
endfunction()
