# The same kernels and workspace back every C++ Fortran potential.
find_package(Threads REQUIRED)
include(CheckFortranCompilerFlag)
set(_rgpot_fortran_options)
set(_rgpot_fortran_fp_contract_off "")
foreach(flag IN ITEMS -std=f2018 -fimplicit-none -Wall
                      -Wno-unused-dummy-argument -fvisibility=hidden
                      -ffp-contract=off)
  string(MAKE_C_IDENTIFIER "RGPOT_FORTRAN_${flag}" supported)
  check_fortran_compiler_flag("${flag}" ${supported})
  if(${supported})
    list(APPEND _rgpot_fortran_options "${flag}")
    if(flag STREQUAL "-ffp-contract=off")
      set(_rgpot_fortran_fp_contract_off "${flag}")
    endif()
  endif()
endforeach()
# The installed C++ interface must not hand its own flag to Fortran.
set(RGPOT_FORTRAN_FP_CONTRACT_OFF "${_rgpot_fortran_fp_contract_off}" PARENT_SCOPE)

set(_rgpot_common_sources
    rgpot_kinds.f90 rgpot_error_text.f90 rgpot_ferror.f90
    rgpot_neighbors.f90 rgpot_workspace.f90)
set(_rgpot_kernel_sources
    rgpot_cuh2.f90 rgpot_cuh2_capi.f90
    rgpot_eam_al.f90 rgpot_eam_al_capi.f90
    rgpot_edip.f90 rgpot_edip_capi.f90
    rgpot_fehe.f90 rgpot_fehe_capi.f90
    rgpot_lenosky.f90 rgpot_lenosky_capi.f90
    rgpot_sw.f90 rgpot_sw_capi.f90
    rgpot_tersoff.f90 rgpot_tersoff_capi.f90
    rgpot_water_h.f90 rgpot_water_h_capi.f90
    water_h_image.cc)

set_source_files_properties(water_h_image.cc
  PROPERTIES COMPILE_OPTIONS "${RGPOT_FP_CONTRACT_OFF}")

function(rgpot_fortran_target target module_directory hide_symbols)
  file(MAKE_DIRECTORY "${module_directory}")
  set_target_properties(${target} PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    Fortran_MODULE_DIRECTORY "${module_directory}")
  target_include_directories(${target}
    PUBLIC "$<BUILD_INTERFACE:${module_directory}>")
  # The CuH2 plugin links the umbrella after that target exists, the same
  # choice as the Meson build. Linking the static neighbour archive here
  # would give the plugin its own Neighbours generation counter.
  if(NOT target STREQUAL "rgpot_cuh2")
    target_link_libraries(${target} PRIVATE rgpot_nlist)
  endif()
  foreach(flag IN LISTS _rgpot_fortran_options)
    if(NOT hide_symbols AND flag STREQUAL "-fvisibility=hidden")
      continue()
    endif()
    target_compile_options(${target} PRIVATE
      "$<$<COMPILE_LANGUAGE:Fortran>:${flag}>")
  endforeach()
endfunction()

# The kernels are preprocessed, as in the meson build.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel" OR
   CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
  set(_rgpot_fortran_pp "-fpp")
else()
  set(_rgpot_fortran_pp "-cpp")
endif()

# Keeping the kernels in an archive lets librgpot hide their module and
# bind(c) symbols while leaving the C++ potential classes visible.
add_library(rgpot_fortran_kernels STATIC
  ${_rgpot_common_sources} ${_rgpot_kernel_sources})
target_compile_options(rgpot_fortran_kernels PRIVATE
  "$<$<COMPILE_LANGUAGE:Fortran>:${_rgpot_fortran_pp}>")
rgpot_fortran_target(rgpot_fortran_kernels "${CMAKE_CURRENT_BINARY_DIR}/modules" TRUE)
set_target_properties(rgpot_fortran_kernels PROPERTIES CXX_VISIBILITY_PRESET hidden)
# rgpot_sw.f90 includes sw_centred_body.inc. The Ninja generator scans a
# preprocessed copy in the build tree, and finds the include, and so the
# dependency on it, only through an include directory.
target_include_directories(rgpot_fortran_kernels PRIVATE
  "$<$<COMPILE_LANGUAGE:Fortran>:${CMAKE_CURRENT_SOURCE_DIR}>")

# A C++-only installed consumer does not initialize CMake's Fortran
# runtime discovery. Carry the additional runtime libraries in the
# archive's link interface without requiring a Fortran compiler there.
#
# On macOS the C++ link is Apple clang. It does not search the gfortran
# library directory, so a bare -lemutls_w fails the consumer
# (ld: library 'emutls_w' not found). Name each extra runtime by the file
# the Fortran driver opens, leaving SDK stubs and platform implicit
# directories as bare names. A shared library also contributes its
# directory as an rpath, which is how dyld loads libgfortran from the
# same prefix. Paths inside CMAKE_INSTALL_PREFIX export relative to
# $<INSTALL_PREFIX>; runtimes outside it stay tied to their build-time
# prefix (e.g. a Homebrew or conda toolchain).
function(_rgpot_resolve_fortran_runtime runtime out_var)
  set(_found "")
  if(IS_ABSOLUTE "${runtime}")
    get_filename_component(_found "${runtime}" ABSOLUTE)
  elseif(runtime MATCHES "^-")
    set(_found "${runtime}")
  else()
    foreach(_suf IN LISTS CMAKE_FIND_LIBRARY_SUFFIXES)
      foreach(_pre IN LISTS CMAKE_FIND_LIBRARY_PREFIXES)
        set(_name "${_pre}${runtime}${_suf}")
        execute_process(
          COMMAND "${CMAKE_Fortran_COMPILER}" "-print-file-name=${_name}"
          OUTPUT_VARIABLE _printed
          OUTPUT_STRIP_TRAILING_WHITESPACE
          ERROR_QUIET
          RESULT_VARIABLE _rc)
        if(_rc EQUAL 0 AND IS_ABSOLUTE "${_printed}"
           AND EXISTS "${_printed}" AND NOT IS_DIRECTORY "${_printed}")
          if(NOT "${_printed}" STREQUAL "${_name}")
            set(_found "${_printed}")
            break()
          endif()
        endif()
      endforeach()
      if(_found)
        break()
      endif()
    endforeach()
    if(NOT _found)
      foreach(_dir IN LISTS CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES)
        foreach(_suf IN LISTS CMAKE_FIND_LIBRARY_SUFFIXES)
          foreach(_pre IN LISTS CMAKE_FIND_LIBRARY_PREFIXES)
            set(_cand "${_dir}/${_pre}${runtime}${_suf}")
            if(EXISTS "${_cand}" AND NOT IS_DIRECTORY "${_cand}")
              set(_found "${_cand}")
              break()
            endif()
          endforeach()
          if(_found)
            break()
          endif()
        endforeach()
        if(_found)
          break()
        endif()
      endforeach()
    endif()
    if(_found)
      get_filename_component(_found "${_found}" ABSOLUTE)
      get_filename_component(_found_dir "${_found}" DIRECTORY)
      if(_found MATCHES "\\.tbd$"
         OR _found_dir IN_LIST _rgpot_platform_link_dirs)
        set(_found "${runtime}")
      endif()
    endif()
  endif()
  if(NOT _found)
    set(_found "${runtime}")
  endif()
  set(${out_var} "${_found}" PARENT_SCOPE)
endfunction()

function(_rgpot_install_runtime_path path out_var)
  set(_out "${path}")
  if(IS_ABSOLUTE "${path}" AND _rgpot_install_prefix
     AND NOT _rgpot_install_prefix STREQUAL "/")
    string(FIND "${path}/" "${_rgpot_install_prefix}/" _pos)
    if(_pos EQUAL 0)
      if(path STREQUAL _rgpot_install_prefix)
        set(_out "$<INSTALL_PREFIX>")
      else()
        file(RELATIVE_PATH _rel "${_rgpot_install_prefix}" "${path}")
        set(_out "$<INSTALL_PREFIX>/${_rel}")
      endif()
    endif()
  endif()
  set(${out_var} "${_out}" PARENT_SCOPE)
endfunction()

set(_rgpot_fortran_runtime ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
list(REMOVE_ITEM _rgpot_fortran_runtime ${CMAKE_CXX_IMPLICIT_LINK_LIBRARIES})
list(REMOVE_DUPLICATES _rgpot_fortran_runtime)
set(_rgpot_fortran_runtime_links)
set(_rgpot_fortran_runtime_rpath)
if(APPLE)
  set(_rgpot_platform_link_dirs)
  foreach(_dir IN LISTS CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES)
    get_filename_component(_dir_abs "${_dir}" ABSOLUTE)
    list(APPEND _rgpot_platform_link_dirs "${_dir_abs}")
  endforeach()
  set(_rgpot_install_prefix "")
  if(CMAKE_INSTALL_PREFIX)
    get_filename_component(_rgpot_install_prefix "${CMAKE_INSTALL_PREFIX}" ABSOLUTE)
  endif()
endif()
foreach(runtime IN LISTS _rgpot_fortran_runtime)
  if(APPLE)
    _rgpot_resolve_fortran_runtime("${runtime}" _rgpot_ft_file)
    _rgpot_install_runtime_path("${_rgpot_ft_file}" _rgpot_ft_item)
    string(REPLACE "," "$<COMMA>" _rgpot_ft_item "${_rgpot_ft_item}")
  else()
    set(_rgpot_ft_file "${runtime}")
    set(_rgpot_ft_item "${runtime}")
  endif()
  list(APPEND _rgpot_fortran_runtime_links "${_rgpot_ft_item}")
  if(APPLE AND IS_ABSOLUTE "${_rgpot_ft_file}"
     AND _rgpot_ft_file MATCHES "\\.(dylib|so)(\\.[0-9]+)*$")
    get_filename_component(_rgpot_ft_dir "${_rgpot_ft_file}" DIRECTORY)
    if(NOT _rgpot_ft_dir IN_LIST _rgpot_platform_link_dirs)
      _rgpot_install_runtime_path("${_rgpot_ft_dir}" _rgpot_ft_rpath)
      list(APPEND _rgpot_fortran_runtime_rpath "${_rgpot_ft_rpath}")
    endif()
  endif()
endforeach()
if(APPLE AND _rgpot_fortran_runtime_rpath)
  list(REMOVE_DUPLICATES _rgpot_fortran_runtime_rpath)
  foreach(dir IN LISTS _rgpot_fortran_runtime_rpath)
    # A static library's PRIVATE link items export inside $<LINK_ONLY:...>,
    # which splits on unescaped commas.
    string(REPLACE "," "$<COMMA>" _rgpot_rpath_dir "${dir}")
    target_link_libraries(rgpot_fortran_kernels PRIVATE
      "$<INSTALL_INTERFACE:-Wl$<COMMA>-rpath$<COMMA>${_rgpot_rpath_dir}>")
  endforeach()
endif()
foreach(runtime IN LISTS _rgpot_fortran_runtime_links)
  target_link_libraries(rgpot_fortran_kernels PRIVATE
    "$<INSTALL_INTERFACE:${runtime}>")
endforeach()

# The direct CuH2 plugin is a separate public bind(c) entry point.
add_library(rgpot_cuh2 SHARED ${_rgpot_common_sources}
  rgpot_cuh2.f90 rgpot_cuh2_capi.f90)
if(MSVC)
  target_sources(rgpot_cuh2 PRIVATE rgpot_cuh2.def)
endif()
rgpot_fortran_target(rgpot_cuh2 "${CMAKE_CURRENT_BINARY_DIR}/cuh2-modules" FALSE)
# On macOS the parent links this plugin with the C++ driver, beside the
# umbrella archive. The Fortran driver does not pull libc++, OpenMP or
# libSystem, and it records an older macOS version than the C++ objects.
