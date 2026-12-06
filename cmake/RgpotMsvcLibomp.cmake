# Classic MSVC /openmp links vcomp. That runtime has no
# omp_set_max_active_levels. conda-forge's llvm-openmp import library
# names the redistributable libomp.dll and is already on the Windows CI
# prefix. Visual Studio's libomp140 DLL is not redistributable and is
# never searched for. When the prefix runtime is absent, FindOpenMP keeps
# /openmp and vcomp.
#
# Call rgpot_use_prefix_libomp before find_package(OpenMP). REQUIRE_FLAG
# keeps a compiler that rejects /openmp:llvm on vcomp. The installed
# config omits REQUIRE_FLAG: a static consumer must link the same import
# library, and link-only usage does not compile the consumer with the flag.

set(RGPOT_MSVC_LIBOMP_NODEFAULTLIB /NODEFAULTLIB:vcomp /NODEFAULTLIB:vcompd
                                   /NODEFAULTLIB:libomp)
set(_RGPOT_LIBOMP_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/msvc_prefix_libomp.py")

function(rgpot_use_prefix_libomp)
  cmake_parse_arguments(PARSE_ARGV 0 ARG "REQUIRE_FLAG" "" "")
  set(RGPOT_PREFIX_LIBOMP OFF PARENT_SCOPE)
  # clang-cl and Intel's MSVC-like front ends are not this path. cl.exe
  # reports its id as MSVC.
  if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
    return()
  endif()
  if(ARG_REQUIRE_FLAG)
    set(_flags "${OpenMP_CXX_FLAGS}")
    string(REGEX REPLACE "^[-/]" "" _flag_body "${_flags}")
    if(_flags AND NOT _flags MATCHES "NOTFOUND" AND NOT _flag_body STREQUAL "openmp:llvm")
      message(STATUS "rgpot: MSVC OpenMP flags left as set (${_flags})")
      return()
    endif()
  endif()
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(NOT Python3_EXECUTABLE OR NOT EXISTS "${_RGPOT_LIBOMP_SCRIPT}")
    if(ARG_REQUIRE_FLAG)
      message(STATUS "rgpot: MSVC OpenMP runtime is vcomp (/openmp)")
    endif()
    return()
  endif()
  execute_process(
    COMMAND "${Python3_EXECUTABLE}" "${_RGPOT_LIBOMP_SCRIPT}"
    RESULT_VARIABLE _rc
    OUTPUT_VARIABLE _lib
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(NOT _rc EQUAL 0 OR NOT EXISTS "${_lib}")
    if(ARG_REQUIRE_FLAG)
      message(STATUS "rgpot: MSVC OpenMP runtime is vcomp (/openmp)")
    endif()
    return()
  endif()
  if(ARG_REQUIRE_FLAG)
    # Compile only. Linking would accept whichever libomp.lib is on LIB,
    # including the non-redistributable Visual Studio import library.
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("/openmp:llvm" RGPOT_CL_ACCEPTS_OPENMP_LLVM)
    if(NOT RGPOT_CL_ACCEPTS_OPENMP_LLVM)
      message(
        STATUS
          "rgpot: cl does not accept /openmp:llvm; MSVC OpenMP runtime is vcomp"
      )
      return()
    endif()
  endif()
  set(OpenMP_CXX_FLAGS
      "-openmp:llvm"
      CACHE STRING "CXX compiler flags for OpenMP parallelization" FORCE)
  set(OpenMP_CXX_LIB_NAMES
      "libomp"
      CACHE STRING "CXX compiler libraries for OpenMP parallelization" FORCE)
  set(OpenMP_libomp_LIBRARY
      "${_lib}"
      CACHE FILEPATH "Prefix LLVM OpenMP import library" FORCE)
  set(RGPOT_PREFIX_LIBOMP ON PARENT_SCOPE)
  message(STATUS "rgpot: MSVC OpenMP runtime is prefix libomp (${_lib})")
endfunction()
