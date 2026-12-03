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
set(_rgpot_fortran_runtime ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
list(REMOVE_ITEM _rgpot_fortran_runtime ${CMAKE_CXX_IMPLICIT_LINK_LIBRARIES})
list(REMOVE_DUPLICATES _rgpot_fortran_runtime)
foreach(runtime IN LISTS _rgpot_fortran_runtime)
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
