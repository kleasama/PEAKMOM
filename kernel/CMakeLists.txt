cmake_minimum_required(VERSION 3.22)
# Windows: ifx and icx when on PATH (oneAPI setvars) and FC, CC, CXX unset; Ninja from
# Visual Studio (any drive, via vswhere) when not on PATH
if(CMAKE_HOST_WIN32)
  find_program(PM_IFX ifx NO_CACHE)
  find_program(PM_ICX icx NO_CACHE)
  if(PM_IFX AND NOT DEFINED ENV{FC})
    set(ENV{FC} ${PM_IFX})
  endif()
  if(PM_ICX AND NOT DEFINED ENV{CC})
    set(ENV{CC} ${PM_ICX})
  endif()
  if(PM_ICX AND NOT DEFINED ENV{CXX})
    set(ENV{CXX} ${PM_ICX})
  endif()
  set(PM_PF86 "ProgramFiles(x86)")
  find_program(PM_VSWHERE vswhere NO_CACHE
    PATHS "$ENV{${PM_PF86}}/Microsoft Visual Studio/Installer")
  if(PM_VSWHERE)
    execute_process(COMMAND ${PM_VSWHERE} -latest -products * -property installationPath
      OUTPUT_VARIABLE PM_VS OUTPUT_STRIP_TRAILING_WHITESPACE)
  endif()
  find_program(CMAKE_MAKE_PROGRAM ninja
    PATHS "${PM_VS}/Common7/IDE/CommonExtensions/Microsoft/CMake/Ninja")
endif()
project(peakmom VERSION 1.1.0 LANGUAGES Fortran C)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)
set(PM_WIN $<PLATFORM_ID:Windows>)
# install prefix in the build tree: no write outside the checkout
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX ${CMAKE_BINARY_DIR}/inst CACHE PATH "Install prefix" FORCE)
endif()

# ---- Options
# PM_MARCH avx2 (default; AVX2 + FMA), sse2 (x86-64 baseline) or native (host).  arm64:
# avx2 and sse2 give the baseline (NEON).
set(PM_MARCH avx2 CACHE STRING "SIMD target: avx2, sse2 or native")
set_property(CACHE PM_MARCH PROPERTY STRINGS avx2 sse2 native)
if(NOT PM_MARCH MATCHES "^(avx2|sse2|native)$")
  message(FATAL_ERROR "PM_MARCH ${PM_MARCH}: avx2, sse2 or native")
endif()
option(PM_COVERAGE "Instrument the library and its tests for gcov" OFF)
set(PM_COV $<$<BOOL:${PM_COVERAGE}>:--coverage>)

string(TOUPPER "${CMAKE_SYSTEM_PROCESSOR}" PM_CPU)
set(PM_X86 OFF)
if(PM_CPU MATCHES "^(X86_64|AMD64)$")
  set(PM_X86 ON)
endif()

# ---- Flags: GNU or IntelLLVM (Windows: MSVC spelling).  PM_FSTD all Fortran, PM_FFLAGS
# library, PM_FTEST tests, PM_SIMD_<march> x86-64 SIMD, PM_FLINK library link.  Intel:
# IEEE arithmetic as GNU, static runtime.
set(PM_IFP -fp-model=precise -fimf-arch-consistency=true -no-ftz)
if(CMAKE_Fortran_COMPILER_ID STREQUAL IntelLLVM AND WIN32)
  set(PM_IFP /fp:precise /Qimf-arch-consistency:true /Qftz-)
  set(PM_FSTD /stand:f18 /warn:all,errors,stderrors ${PM_IFP})
  set(PM_FFLAGS ${PM_FSTD} /recursive $<$<CONFIG:Release>:/O2>
    $<$<CONFIG:Debug>:/Od /check:all,noarg_temp_created,nouninit /traceback>)
  set(PM_FTEST ${PM_FSTD} /O2)
  set(PM_SIMD_avx2 /arch:CORE-AVX2)
  set(PM_SIMD_native /QxHost)
  set(CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded$<$<CONFIG:Debug>:Debug>)
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL IntelLLVM)
  set(PM_FSTD -stand f18 -warn all,errors,stderrors ${PM_IFP})
  set(PM_FFLAGS ${PM_FSTD} -recursive $<$<CONFIG:Release>:-O2>
    $<$<CONFIG:Debug>:-O0 -g -check all,noarg_temp_created,nouninit -traceback>)
  set(PM_FTEST ${PM_FSTD} -O2)
  set(PM_SIMD_avx2 -march=core-avx2)
  set(PM_SIMD_native -xHost)
  set(PM_FLINK -static-intel)
  set(CMAKE_C_IMPLICIT_LINK_LIBRARIES "")  # ifx links its runtime statically
else()
  set(PM_FSTD -std=f2018 -ffree-line-length-90 -Wall -Wextra -Wpedantic -Werror)
  # dynamic: vectorise loops of variable trip count.  PM_UNROLL: unroll the short loops over
  # vertices and shapes.  x86-64 only: with -fpeel-loops GCC 16.2 on arm64 makes any() wrong
  # (pm_touch, kernel_strip), and -funroll-loops gives wrong results there too
  set(PM_UNROLL "")
  if(PM_X86)
    set(PM_UNROLL -funswitch-loops -fpeel-loops --param=max-completely-peeled-insns=400)
  endif()
  set(PM_FFLAGS ${PM_FSTD} -frecursive -fstack-arrays
    $<$<CONFIG:Release>:-O2 -fvect-cost-model=dynamic -fno-tree-loop-distribute-patterns
      -fno-semantic-interposition -falign-functions=32 ${PM_UNROLL}>
    $<$<CONFIG:Debug>:-O0 -g -fcheck=all -fbacktrace>)
  # tests: no -Wextra, exact == on reals is intended
  set(PM_FTEST -std=f2018 -ffree-line-length-90 -O2 -Wall -Werror)
  set(PM_SIMD_avx2 -march=x86-64-v3)
  set(PM_SIMD_native -march=native)
  # GCC runtime static in the library on Windows and macOS.  Linux: libgfortran.a is not
  # PIC, so the library needs libgfortran5.
  set(PM_FLINK
    $<$<PLATFORM_ID:Windows,Darwin>:-static-libgcc -static-libgfortran -static-libquadmath>)
endif()
# PM_FLAGS: every compile of the library and the Fortran suites; PM_LFLAGS: their links
set(PM_SIMD "")
if(PM_X86)
  set(PM_SIMD ${PM_SIMD_${PM_MARCH}})
elseif(PM_MARCH STREQUAL native AND CMAKE_Fortran_COMPILER_ID STREQUAL GNU)
  set(PM_SIMD -mcpu=native)
endif()
message(STATUS "PM_MARCH ${PM_MARCH}: '${PM_SIMD}'")
set(PM_FLAGS ${PM_SIMD} ${PM_COV})
set(PM_LFLAGS ${PM_FLAGS})
if(WIN32 AND CMAKE_Fortran_COMPILER_ID STREQUAL IntelLLVM)
  set(PM_LFLAGS ${PM_COV})  # link.exe: no SIMD flags
endif()
# PM_CL: C compiler with the cl front end (icx on Windows)
if(CMAKE_C_SIMULATE_ID STREQUAL "MSVC")  # quoted: MSVC is also a variable
  set(PM_CL ON)
  # debug-option-simd: icx warns of C++ debug iterators at any OpenMP with /MTd; C has none
  set(PM_CFLAGS /std:c11 /O2 /W4 /WX -Wno-debug-option-simd -D_CRT_SECURE_NO_WARNINGS ${PM_IFP})
else()
  set(PM_CFLAGS -std=gnu11 -O2 -Wall -Wextra -Wpedantic -Werror
    $<$<C_COMPILER_ID:IntelLLVM>:${PM_IFP}>)
endif()
# MinGW: GCC runtime static in test programs
set(PM_STATIC $<$<BOOL:${MINGW}>:-static>)
find_package(Python3 COMPONENTS Interpreter)

# ---- Library: peakmom_core (objects), peakmom (shared, no lib prefix)
set(PM_SOURCES
  src/pm_kinds.f90 src/pm_shapes.f90 src/pm_tables.f90 src/pm_fmath.f90
  src/pm_quadrature.f90 src/pm_geom.f90 src/pm_touch.f90 src/pm_static.f90
  src/pm_point.f90 src/pm_near.f90 src/pm_far.f90 src/pm_pw.f90 src/pm_orders.f90
  src/pm_moments.f90 src/pm_compose.f90 src/pm_cnear.f90 src/pm_cmap.f90
  src/pm_corders.f90 src/pm_curved.f90 src/pm_api.f90)
set_source_files_properties(src/pm_far.f90 PROPERTIES OBJECT_DEPENDS
  ${CMAKE_CURRENT_SOURCE_DIR}/src/pm_far_core.inc)
set(PM_COMPOSE_INC src/pm_compose_l.inc src/pm_compose_k.inc
  src/pm_compose_far.inc)
list(TRANSFORM PM_COMPOSE_INC PREPEND ${CMAKE_CURRENT_SOURCE_DIR}/)
set_source_files_properties(src/pm_compose.f90 PROPERTIES OBJECT_DEPENDS "${PM_COMPOSE_INC}")
# GNU: vector sums (reassociation) in these files only.  Not in pm_far (sums in lanes: the
# flag turns the wrong loop into vectors), pm_near, pm_static, pm_point,
# pm_cnear, pm_curved (cancellation), pm_fmath (a batch equals its single calls)
if(CMAKE_Fortran_COMPILER_ID STREQUAL GNU)
  set_source_files_properties(src/pm_compose.f90 src/pm_touch.f90 PROPERTIES COMPILE_OPTIONS
    "$<$<CONFIG:Release>:-fno-math-errno;-fno-trapping-math;-fno-signed-zeros;-fassociative-math>")
endif()

add_library(peakmom_core OBJECT ${PM_SOURCES})
target_compile_options(peakmom_core PRIVATE
  $<$<COMPILE_LANGUAGE:Fortran>:${PM_FFLAGS} ${PM_FLAGS}>
  $<$<COMPILE_LANGUAGE:C>:${PM_CFLAGS} ${PM_FLAGS}>)
set_target_properties(peakmom_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
add_library(peakmom SHARED $<TARGET_OBJECTS:peakmom_core> exports.def)
set_target_properties(peakmom PROPERTIES PREFIX "" IMPORT_PREFIX "" OUTPUT_NAME_DEBUG peakmom_debug
  LINKER_LANGUAGE Fortran)
target_link_options(peakmom PRIVATE ${PM_LFLAGS} ${PM_FLINK})
# export the names of exports.def only.  Windows reads the file; Linux: version script; macOS:
# symbol list
if(NOT WIN32)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS exports.def)
  file(STRINGS exports.def PM_EXPORTS REGEX "peakmom_")
  list(TRANSFORM PM_EXPORTS STRIP)
  set(PM_EXPFILE ${CMAKE_CURRENT_BINARY_DIR}/exports.txt)
  if(APPLE)
    list(TRANSFORM PM_EXPORTS PREPEND _)
    list(JOIN PM_EXPORTS "\n" PM_EXPORTS)
    file(CONFIGURE OUTPUT ${PM_EXPFILE} CONTENT "${PM_EXPORTS}\n")
    target_link_options(peakmom PRIVATE -Wl,-exported_symbols_list,${PM_EXPFILE})
  else()
    list(JOIN PM_EXPORTS "; " PM_EXPORTS)
    file(CONFIGURE OUTPUT ${PM_EXPFILE} CONTENT "{ global: ${PM_EXPORTS}; local: *; };\n")
    target_link_options(peakmom PRIVATE -Wl,-z,nodelete -Wl,--version-script=${PM_EXPFILE})
  endif()
  set_target_properties(peakmom PROPERTIES LINK_DEPENDS ${PM_EXPFILE})
endif()

# pip install (scikit-build-core): library and binding only
if(SKBUILD)
  install(TARGETS peakmom LIBRARY DESTINATION peakmom RUNTIME DESTINATION peakmom
    ARCHIVE EXCLUDE_FROM_ALL)
  install(FILES peakmom.py DESTINATION peakmom RENAME __init__.py)
  return()
endif()

# peakmom.mod of the Fortran interface, for the install
add_library(peakmom_mod OBJECT peakmom.f90)
target_compile_options(peakmom_mod PRIVATE ${PM_FSTD})
set_target_properties(peakmom_mod PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_api)

# copy to ../lib by rename: a running process never reads a partial file
set(PM_LIB ${CMAKE_CURRENT_SOURCE_DIR}/../lib)
file(MAKE_DIRECTORY ${PM_LIB})
add_custom_command(TARGET peakmom POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:peakmom> ${PM_LIB}/$<TARGET_FILE_NAME:peakmom>.tmp
  COMMAND ${CMAKE_COMMAND} -E rename ${PM_LIB}/$<TARGET_FILE_NAME:peakmom>.tmp
    ${PM_LIB}/$<TARGET_FILE_NAME:peakmom>)

# ---- Fortran suites: one ctest <theme>.<case> per case label of test/test_<theme>.f90
set(PM_THEMES api operators geometry scale points symmetry identity convergence extremes
  rules curved curvedcb crot cnear)
foreach(t ${PM_THEMES})
  file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/test/test_${t}.f90 lines REGEX "^ *case *\\(")
  file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/test/test_${t}.f90 cases
    REGEX "^ *case \\('[a-z0-9_]+'(, '[a-z0-9_]+')*\\) *$")
  if(NOT "${lines}" STREQUAL "${cases}")
    message(FATAL_ERROR "test/test_${t}.f90: a case line other than case ('a', 'b_2', ...)")
  endif()
  string(REGEX MATCHALL "'[a-z0-9_]+'" cases "${cases}")
  string(REPLACE "'" "" PM_CHECKS_${t} "${cases}")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS test/test_${t}.f90)
endforeach()

enable_testing()
add_library(test_common OBJECT test/test_common.f90)
target_compile_options(test_common PRIVATE ${PM_FTEST} ${PM_FLAGS})
target_link_libraries(test_common PRIVATE peakmom_core)
foreach(t accuracy ${PM_THEMES})
  add_executable(test_${t} test/test_${t}.f90)
  target_compile_options(test_${t} PRIVATE ${PM_FTEST} ${PM_FLAGS})
  target_link_libraries(test_${t} PRIVATE test_common peakmom_core)
  target_link_options(test_${t} PRIVATE ${PM_LFLAGS} ${PM_STATIC})
endforeach()
target_sources(test_curved PRIVATE test/test_curved_data.f90)
add_test(NAME accuracy COMMAND test_accuracy ${CMAKE_CURRENT_SOURCE_DIR}/test)
foreach(t ${PM_THEMES})
  foreach(c ${PM_CHECKS_${t}})
    add_test(NAME ${t}.${c} COMMAND test_${t} ${c})
    set_tests_properties(${t}.${c} PROPERTIES LABELS ${t} SKIP_RETURN_CODE 77)
  endforeach()
endforeach()

# ---- C suites: ABI, OpenMP threads (caller threads)
find_package(OpenMP COMPONENTS C)
set(PM_CSUITES c)
if(OpenMP_C_FOUND)
  list(APPEND PM_CSUITES threads)
endif()
foreach(t ${PM_CSUITES})
  add_executable(test_${t} test/test_${t}.c)
  target_compile_options(test_${t} PRIVATE ${PM_CFLAGS} ${PM_COV})
  target_link_libraries(test_${t} PRIVATE peakmom_core $<$<STREQUAL:${t},threads>:OpenMP::OpenMP_C>)
  set_target_properties(test_${t} PROPERTIES LINKER_LANGUAGE Fortran)
  target_link_options(test_${t} PRIVATE ${PM_COV} ${PM_STATIC}
    $<$<AND:$<Fortran_COMPILER_ID:IntelLLVM>,$<NOT:${PM_WIN}>>:-nofor-main>)
  add_test(NAME ${t} COMMAND test_${t})
endforeach()

# ---- memcheck: every check under valgrind; test presets skip label memcheck
find_program(PM_VALGRIND valgrind)
if(PM_VALGRIND)
  set(PM_VG ${PM_VALGRIND} -q --error-exitcode=1)
  add_test(NAME memcheck.accuracy COMMAND ${PM_VG} $<TARGET_FILE:test_accuracy>
    ${CMAKE_CURRENT_SOURCE_DIR}/test)
  add_test(NAME memcheck.c COMMAND ${PM_VG} $<TARGET_FILE:test_c>)
  set(PM_MEMCHECK memcheck.accuracy memcheck.c)
  foreach(t ${PM_THEMES})
    foreach(c ${PM_CHECKS_${t}})
      add_test(NAME memcheck.${t}.${c} COMMAND ${PM_VG} $<TARGET_FILE:test_${t}> ${c})
      list(APPEND PM_MEMCHECK memcheck.${t}.${c})
    endforeach()
  endforeach()
  set_tests_properties(${PM_MEMCHECK} PROPERTIES LABELS memcheck SKIP_RETURN_CODE 77)
endif()

# ---- Octave gateway peakmom.mex (8.4+: interleaved complex); MATLAB: build_mex.m
find_program(PM_MKOCTFILE mkoctfile)
find_program(PM_OCTAVE octave-cli)
if(PM_MKOCTFILE AND PM_OCTAVE)
  execute_process(COMMAND ${PM_OCTAVE} --norc --quiet --eval "disp(OCTAVE_VERSION)"
    OUTPUT_VARIABLE PM_OCTAVE_VERSION OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "Octave ${PM_OCTAVE_VERSION}")
endif()
if(PM_OCTAVE_VERSION VERSION_GREATER_EQUAL 8.4)
  set(PM_MEX ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/peakmom.mex)
  # -Werror in CI only: mkoctfile adds distribution CFLAGS.  No path in -o: it does not
  # quote a space there
  add_custom_command(OUTPUT ${PM_MEX} DEPENDS peakmom_mex.c peakmom_help.m
    COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}
      ${PM_MKOCTFILE} --mex -R2018a -Wall -Wextra $<$<BOOL:$ENV{CI}>:-Werror> -o peakmom.mex
      ${CMAKE_CURRENT_SOURCE_DIR}/peakmom_mex.c
    COMMAND ${CMAKE_COMMAND} -E copy ${CMAKE_CURRENT_SOURCE_DIR}/peakmom_help.m
      ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/peakmom.m
    COMMAND ${CMAKE_COMMAND} -E copy ${PM_MEX} ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/peakmom.m ${PM_LIB})
  add_custom_target(peakmom_mex ALL DEPENDS ${PM_MEX})
  add_test(NAME build_mex COMMAND ${PM_OCTAVE} --norc --quiet --eval "addpath('${CMAKE_CURRENT_SOURCE_DIR}'); \
build_mex; addpath('${PM_LIB}'); disp(peakmom('version'))")
  set_tests_properties(build_mex PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
    PASS_REGULAR_EXPRESSION "${PROJECT_VERSION_MAJOR} +${PROJECT_VERSION_MINOR} +${PROJECT_VERSION_PATCH}")
  add_test(NAME gateway_input COMMAND ${PM_OCTAVE} --norc --quiet --eval "addpath('${CMAKE_RUNTIME_OUTPUT_DIRECTORY}'); \
addpath('${CMAKE_CURRENT_SOURCE_DIR}/test'); test_mex")
  set_tests_properties(gateway_input PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
    PASS_REGULAR_EXPRESSION "gateway input: 1")
endif()

# ---- Examples and benchmarks: same build, same ctest.  After Octave (PM_OCTAVE_VERSION)
add_subdirectory(${PROJECT_SOURCE_DIR}/../benchmark ${CMAKE_BINARY_DIR}/benchmark)

# ---- Install: library, C header, Fortran interface, Python package beside the library,
# peakmom::peakmom config, peakmom.pc.  CMAKE_INSTALL_LIBDIR: any depth (lib/x86_64-linux-gnu)
include(GNUInstallDirs)
set(PM_PYDEST $<IF:${PM_WIN},${CMAKE_INSTALL_BINDIR},${CMAKE_INSTALL_LIBDIR}>)
include(CMakePackageConfigHelpers)
# MinGW: the one runtime DLL the library still loads goes beside it
if(MINGW)
  get_filename_component(PM_CC_DIR ${CMAKE_C_COMPILER} DIRECTORY)
  find_file(PM_WINPTHREAD libwinpthread-1.dll HINTS ${PM_CC_DIR} REQUIRED NO_DEFAULT_PATH)
  install(FILES ${PM_WINPTHREAD} DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
install(TARGETS peakmom EXPORT peakmomTargets LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES peakmom.h ${CMAKE_BINARY_DIR}/mod_api/peakmom.mod DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
# gateway sources and examples: share/peakmom
install(FILES peakmom.f90 peakmom_mex.c peakmom_help.m build_mex.m ../LICENSE
  DESTINATION ${CMAKE_INSTALL_DATADIR}/peakmom)
set(PM_EX ${PROJECT_SOURCE_DIR}/../benchmark/examples)
install(FILES ${PM_EX}/CMakeLists.txt ${PM_EX}/plate.c ${PM_EX}/plate.cpp ${PM_EX}/plate.f90
  ${PM_EX}/plate.m ${PM_EX}/plate.py ${PM_EX}/curved.m DESTINATION ${CMAKE_INSTALL_DATADIR}/peakmom/examples)
install(FILES peakmom.py DESTINATION ${PM_PYDEST}/peakmom RENAME __init__.py)
install(EXPORT peakmomTargets FILE peakmomConfig.cmake NAMESPACE peakmom::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/peakmom)
write_basic_package_version_file(${CMAKE_BINARY_DIR}/peakmomConfigVersion.cmake COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_BINARY_DIR}/peakmomConfigVersion.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/peakmom)
file(RELATIVE_PATH PM_UP ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR}/pkgconfig ${CMAKE_BINARY_DIR})
file(GENERATE OUTPUT ${CMAKE_BINARY_DIR}/peakmom.pc CONTENT "prefix=\${pcfiledir}/${PM_UP}
libdir=\${prefix}/${CMAKE_INSTALL_LIBDIR}
includedir=\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}

Name: peakmom
Description: Galerkin Method-of-Moments integrals for flat and curved triangles
Version: ${PROJECT_VERSION}
Cflags: -I\${includedir}
Libs: -L\${libdir} -l$<TARGET_LINKER_FILE_BASE_NAME:peakmom>
")
install(FILES ${CMAKE_BINARY_DIR}/peakmom.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
# -lpeakmom: link lib<name>.so (.dylib) to it; Windows: peakmom.dll.a
if(NOT WIN32)
  install(CODE "file(CREATE_LINK $<TARGET_FILE_NAME:peakmom> \$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/\
${CMAKE_INSTALL_LIBDIR}/lib$<TARGET_LINKER_FILE_BASE_NAME:peakmom>${CMAKE_SHARED_LIBRARY_SUFFIX} SYMBOLIC)")
endif()

# ---- Python gateway
if(Python3_FOUND)
  add_test(NAME gateway_python COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test/test_python.py)
  set_tests_properties(gateway_python PROPERTIES
    ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>;PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}")
endif()

# ---- Exported symbols (Windows: exports.def is the linker's list)
if(Python3_FOUND AND NOT WIN32)
  add_test(NAME exports COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/../benchmark/gates/exports.py
    $<TARGET_FILE:peakmom> --nm ${CMAKE_NM})
endif()

# ---- Install tests: install to build/<preset>/inst; build the examples against it; import
# explicit folders: CMake searches lib/<triplet> of the host only
set(PM_INSTLIB ${CMAKE_BINARY_DIR}/inst/${CMAKE_INSTALL_LIBDIR})
add_test(NAME install COMMAND ${CMAKE_COMMAND} --install ${CMAKE_BINARY_DIR}
  --prefix ${CMAKE_BINARY_DIR}/inst --config $<CONFIG>)
add_test(NAME consumer COMMAND ${CMAKE_CTEST_COMMAND} --build-and-test
  ${PROJECT_SOURCE_DIR}/../benchmark/examples ${CMAKE_BINARY_DIR}/consumer --build-generator ${CMAKE_GENERATOR}
  --build-makeprogram ${CMAKE_MAKE_PROGRAM} --build-options -Dpeakmom_DIR=${PM_INSTLIB}/cmake/peakmom -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
  -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER} --test-command ${CMAKE_CTEST_COMMAND}
  --output-on-failure)
set_tests_properties(install PROPERTIES FIXTURES_SETUP inst)
set_tests_properties(consumer PROPERTIES FIXTURES_REQUIRED inst
  ENVIRONMENT PKG_CONFIG_PATH=${PM_INSTLIB}/pkgconfig)
if(Python3_FOUND)
  set(PM_PYDIR ${CMAKE_BINARY_DIR}/inst/${PM_PYDEST})
  add_test(NAME install_py COMMAND Python3::Interpreter -c "import os, sys; \
os.environ.pop('PEAKMOM_DLL', None); import peakmom as pm; \
assert os.path.samefile(os.path.dirname(pm.dll_path), sys.argv[1]), pm.dll_path; \
print(*pm.version(), sep='.')" ${PM_PYDIR})
  set_tests_properties(install_py PROPERTIES FIXTURES_REQUIRED inst ENVIRONMENT PYTHONPATH=${PM_PYDIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/inst PASS_REGULAR_EXPRESSION "^${PROJECT_VERSION}")
endif()
