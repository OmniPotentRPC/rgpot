# MIT License
# Copyright 2023--present rgpot developers

# The linkcell and minimage libraries that librgpot loads at run time.
# rgpot_install_neighbour_libs() installs each one where librgpot goes. The
# library is the file its environment variable names while CMake configures,
# or the one scripts/neighbour_libs.py builds with cargo at the commit
# third_party/<name>/PIN names.
function(rgpot_install_neighbour_libs)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  set(_scripts "${CMAKE_CURRENT_SOURCE_DIR}/scripts")
  set(_work "${CMAKE_CURRENT_BINARY_DIR}/neighbour-libs")
  if(WIN32)
    set(_destination "${CMAKE_INSTALL_BINDIR}")
  else()
    set(_destination "${CMAKE_INSTALL_LIBDIR}")
  endif()
  # The Rust target of a MinGW build, as in meson.build.
  set(_target "")
  if(MINGW AND CMAKE_SIZEOF_VOID_P EQUAL 8)
    set(_target "x86_64-pc-windows-gnu")
  endif()
  foreach(_stem IN ITEMS linkcell minimage)
    string(TOUPPER "RGPOT_${_stem}_LIBRARY" _env)
    set(_name "${CMAKE_SHARED_LIBRARY_PREFIX}${_stem}${CMAKE_SHARED_LIBRARY_SUFFIX}")
    if(WIN32)
      set(_name "${_stem}.dll")
    endif()
    execute_process(
      COMMAND "${Python3_EXECUTABLE}" "${_scripts}/host_library_path.py" "${_env}"
      RESULT_VARIABLE _status
      OUTPUT_VARIABLE _library
      OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(NOT _status EQUAL 0)
      message(FATAL_ERROR "reading ${_env} failed")
    endif()
    if(NOT _library STREQUAL "")
      file(TO_CMAKE_PATH "${_library}" _library)
      install(PROGRAMS "${_library}" DESTINATION "${_destination}"
              RENAME "${_name}")
      continue()
    endif()
    if(CMAKE_CROSSCOMPILING AND _target STREQUAL "")
      set(_why "a cross build has to name the library")
    else()
      execute_process(
        COMMAND "${Python3_EXECUTABLE}" "${_scripts}/neighbour_libs.py" prepare
                "${_stem}" "${_work}" ${_target}
        RESULT_VARIABLE _status
        OUTPUT_VARIABLE _why
        ERROR_VARIABLE _error
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_STRIP_TRAILING_WHITESPACE)
      if(NOT _status EQUAL 0 AND _why STREQUAL "")
        set(_why "${_error}")
      endif()
    endif()
    if(NOT _why STREQUAL "")
      message(
        WARNING
          "${_name} is not installed: ${_why}. A periodic potential stops with an error until ${_env} names the library.")
      continue()
    endif()
    set(_built "${CMAKE_CURRENT_BINARY_DIR}/${_name}")
    add_custom_command(
      OUTPUT "${_built}"
      COMMAND "${Python3_EXECUTABLE}" "${_scripts}/neighbour_libs.py" build
              "${_stem}" "${_work}" "${_built}" ${_target}
      DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/third_party/${_stem}/PIN"
              "${CMAKE_CURRENT_SOURCE_DIR}/ci/gha/build-${_stem}.sh"
              "${_scripts}/neighbour_libs.py"
      COMMENT "Building ${_name} with cargo at the pinned commit"
      VERBATIM)
    add_custom_target(rgpot_beside_${_stem} ALL DEPENDS "${_built}")
    install(PROGRAMS "${_built}" DESTINATION "${_destination}")
  endforeach()
endfunction()
