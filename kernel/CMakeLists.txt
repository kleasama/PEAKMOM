cmake_minimum_required(VERSION 3.22)
project(peakmom VERSION 1.2.0 LANGUAGES Fortran C)

find_package(Threads REQUIRED)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)
set(PM_MARCH "" CACHE STRING "-march target (e.g. x86-64-v3 for AVX2/FMA); empty: portable baseline")
set(PM_X86 OFF)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
  set(PM_X86 ON)
endif()
option(PM_V3 "Also build peakmom_v3 for AVX2/FMA, chosen at load time when the CPU supports it" ${PM_X86})
option(PM_V4 "Also build peakmom_v4 for AVX-512 (x86-64-v4), chosen at load time before v3" ${PM_X86})
option(PM_PROFILE "Also build profile_peakmom, one sampled fill for validation/profile.py" OFF)
option(PM_COVERAGE "Instrument the baseline library and its tests for gcov" OFF)
set(PM_WIN $<PLATFORM_ID:Windows>)
set(PM_ARCH $<$<BOOL:${PM_MARCH}>:-march=${PM_MARCH}>)
set(PM_COV $<$<BOOL:${PM_COVERAGE}>:--coverage>)
# Flags by compiler, GNU or IntelLLVM (ifx, icx): PM_FSTD for every Fortran target, PM_FFLAGS
# for the libraries, PM_FTEST for the test programs.  Intel: IEEE arithmetic as with GNU.
set(PM_IFP -fp-model=precise -fimf-arch-consistency=true -no-ftz)
if(CMAKE_Fortran_COMPILER_ID STREQUAL IntelLLVM)
  set(PM_FSTD -stand f18 -warn all,errors,stderrors ${PM_IFP})
  set(PM_FFLAGS ${PM_FSTD} -recursive $<$<CONFIG:Release>:-O3>
    $<$<CONFIG:Debug>:-O0 -g -check all,noarg_temp_created,nouninit -traceback>)
  set(PM_FTEST ${PM_FSTD} -O2)
  set(PM_FLINK -static-intel)
  set(CMAKE_C_IMPLICIT_LINK_LIBRARIES "")  # ifx adds the Intel runtime itself, statically
else()
  set(PM_FSTD -std=f2018 -ffree-line-length-90 -Wall -Wextra -Wpedantic -Werror)
  set(PM_FFLAGS ${PM_FSTD} -frecursive -fstack-arrays
    $<$<CONFIG:Release>:-O3 -fno-tree-loop-distribute-patterns>
    $<$<CONFIG:Debug>:-O0 -g -fcheck=all -fbacktrace>)
  set(PM_FTEST -std=f2018 -ffree-line-length-90 -O2 -Wall -Werror)
  set(PM_FLINK $<${PM_WIN}:-static-libgcc -static-libgfortran -static-libquadmath>)
endif()
set(PM_CFLAGS -std=gnu11 -O2 -Wall -Wextra -Wpedantic -Werror
  $<$<C_COMPILER_ID:IntelLLVM>:${PM_IFP}>)
set(PM_SOURCES
  src/pm_kinds.f90 src/pm_shapes.f90 src/pm_quadrature.f90 src/pm_geom.f90 src/pm_contact.f90
  src/pm_touch.f90
  src/pm_static.f90 src/pm_point.f90 src/pm_near.f90 src/pm_far.f90 src/pm_pw.f90
  src/pm_moments.f90 src/pm_compose.f90 src/pm_api.f90 src/pm_runtime.c)
set_source_files_properties(src/pm_far.f90 PROPERTIES OBJECT_DEPENDS
  ${CMAKE_CURRENT_SOURCE_DIR}/src/pm_far_core.inc)
set(PM_COMPOSE_INC src/pm_compose_l.inc src/pm_compose_lg.inc src/pm_compose_k.inc
  src/pm_compose_kg.inc)
list(TRANSFORM PM_COMPOSE_INC PREPEND ${CMAKE_CURRENT_SOURCE_DIR}/)
set_source_files_properties(src/pm_compose.f90 PROPERTIES OBJECT_DEPENDS "${PM_COMPOSE_INC}")
if(NOT SKBUILD)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../lib)
endif()

# 1 in <out> when the compiler takes -march=<level> and the CPU has the features <ARGN>, those
# peakmom_cpu_v3 or v4 asks, so that the suites of a library are registered only where it runs.
function(pm_host_runs level out)
  include(CheckCSourceRuns)
  set(CMAKE_REQUIRED_FLAGS -march=${level})
  list(TRANSFORM ARGN REPLACE "(.+)" "__builtin_cpu_supports(\"\\1\")")
  list(JOIN ARGN " && " ask)
  check_c_source_runs("__attribute__((target(\"arch=x86-64\"))) int main(void) {
    __builtin_cpu_init(); return !(${ask}); }" ${out})
  set(${out} ${${out}} PARENT_SCOPE)
endfunction()

# The library <name> from the sources compiled with the extra flags <arch>; its suites run
# when <runnable> is true.  The baseline library (cov true) carries the coverage flags.  A
# wheel build (SKBUILD) makes the library alone.
function(pm_library name arch runnable cov)
  set(flags ${arch} $<$<BOOL:${cov}>:${PM_COV}>)
  add_library(${name}_core OBJECT ${PM_SOURCES})
  target_compile_options(${name}_core PRIVATE
    $<$<COMPILE_LANGUAGE:Fortran>:${PM_FFLAGS} ${flags}> $<$<COMPILE_LANGUAGE:C>:${PM_CFLAGS} ${flags}>)
  set_target_properties(${name}_core PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_${name}
    POSITION_INDEPENDENT_CODE ON)
  target_link_libraries(${name}_core PUBLIC Threads::Threads)
  add_library(${name} SHARED $<TARGET_OBJECTS:${name}_core> exports.def)
  set_target_properties(${name} PROPERTIES PREFIX "" IMPORT_PREFIX "" OUTPUT_NAME_DEBUG ${name}_debug
    LINKER_LANGUAGE Fortran)
  target_link_libraries(${name} PRIVATE Threads::Threads)
  target_link_options(${name} PRIVATE ${flags}
    ${PM_FLINK} $<$<NOT:$<PLATFORM_ID:Windows,Darwin>>:-Wl,-z,nodelete>)
  if(SKBUILD)
    return()
  endif()
  # Copied under a temporary name and renamed: a process that has the old library loaded
  # keeps it instead of reading a half-written file.
  add_custom_command(TARGET ${name} POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:${name}>
      ${CMAKE_CURRENT_SOURCE_DIR}/../lib/$<TARGET_FILE_NAME:${name}>.tmp
    COMMAND ${CMAKE_COMMAND} -E rename ${CMAKE_CURRENT_SOURCE_DIR}/../lib/$<TARGET_FILE_NAME:${name}>.tmp
      ${CMAKE_CURRENT_SOURCE_DIR}/../lib/$<TARGET_FILE_NAME:${name}>)
  add_library(test_common_${name} OBJECT test/test_common.f90)
  foreach(t common accuracy ${PM_THEMES})
    if(NOT t STREQUAL common)
      add_executable(test_${t}_${name} test/test_${t}.f90)
      target_link_libraries(test_${t}_${name} PRIVATE test_common_${name})
      target_link_options(test_${t}_${name} PRIVATE ${flags} $<${PM_WIN}:-static>)
    endif()
    target_compile_options(test_${t}_${name} PRIVATE ${PM_FTEST} ${flags})
    set_target_properties(test_${t}_${name} PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_${name})
    target_link_libraries(test_${t}_${name} PRIVATE ${name}_core)
  endforeach()
  target_link_libraries(test_contract_${name} PRIVATE test_x87)
  if(runnable)
    add_test(NAME accuracy_${name} COMMAND test_accuracy_${name} ${CMAKE_CURRENT_SOURCE_DIR}/test)
    foreach(t ${PM_THEMES})
      foreach(c ${PM_CHECKS_${t}})
        add_test(NAME ${t}.${c}.${name} COMMAND test_${t}_${name} ${c})
        set_tests_properties(${t}.${c}.${name} PROPERTIES LABELS "${t};${name}" SKIP_RETURN_CODE 77)
      endforeach()
    endforeach()
  endif()
endfunction()

# The themed suites test/test_<theme>.f90 run the checks named on their command line; each
# check is a test of its own, named by its case label.  Every case line of a suite must be
# a list of labels of [a-z0-9_] on one line, or a check would never run.
set(PM_THEMES contract operators batch geometry scale points symmetry identity convergence extremes)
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
pm_library(peakmom "${PM_ARCH}" ON ON)
set(PM_INSTALL peakmom)
if(PM_X86)
  if(PM_V3)
    pm_host_runs(x86-64-v3 PM_HOST_V3 avx2 fma)
    pm_library(peakmom_v3 -march=x86-64-v3 "${PM_HOST_V3}" OFF)
    list(APPEND PM_INSTALL peakmom_v3)
  endif()
  if(PM_V4)
    pm_host_runs(x86-64-v4 PM_HOST_V4 avx512f avx512dq avx512bw avx512vl avx512cd)
    pm_library(peakmom_v4 "-march=x86-64-v4;-mprefer-vector-width=256" "${PM_HOST_V4}" OFF)
    list(APPEND PM_INSTALL peakmom_v4)
    if(NOT PM_HOST_V4)
      message(STATUS "peakmom_v4 built for AVX-512; this host cannot run it, so its suites are left out")
    endif()
  endif()
endif()
# pip install, python -m build (scikit-build-core): the libraries and the binding as the
# package peakmom of the wheel.
if(SKBUILD)
  install(TARGETS ${PM_INSTALL} LIBRARY DESTINATION peakmom RUNTIME DESTINATION peakmom
    ARCHIVE EXCLUDE_FROM_ALL)
  install(FILES peakmom.py DESTINATION peakmom RENAME __init__.py)
  return()
endif()

# -DPM_PROFILE=ON adds profile_peakmom: one single-threaded fill (test/profile.f90) of the
# release library plus -g, sampled by test/profile_sampler.c.  validation/profile.py runs it
# and turns the samples into lines.
if(PM_PROFILE)
  set(PM_PROFILE_MARCH "x86-64-v3" CACHE STRING "-march of the profile build")
  add_library(peakmom_pg OBJECT ${PM_SOURCES})
  target_compile_options(peakmom_pg PRIVATE -g -march=${PM_PROFILE_MARCH}
    $<$<COMPILE_LANGUAGE:Fortran>:${PM_FFLAGS}> $<$<COMPILE_LANGUAGE:C>:${PM_CFLAGS}>)
  set_target_properties(peakmom_pg PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_pg)
  target_link_libraries(peakmom_pg PUBLIC Threads::Threads)
  add_executable(profile_peakmom test/profile.f90 $<${PM_WIN}:test/profile_sampler.c>)
  target_compile_options(profile_peakmom PRIVATE -g
    $<$<COMPILE_LANGUAGE:Fortran>:${PM_FSTD} -O2>
    $<$<COMPILE_LANGUAGE:C>:${PM_CFLAGS}>)
  set_target_properties(profile_peakmom PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_pg)
  target_link_libraries(profile_peakmom PRIVATE peakmom_pg $<${PM_WIN}:winmm>)
  target_link_options(profile_peakmom PRIVATE $<${PM_WIN}:-static>)
endif()

add_library(test_x87 OBJECT test/x87.c)
target_compile_options(test_x87 PRIVATE ${PM_CFLAGS})
add_executable(test_c test/test_c.c)
target_compile_options(test_c PRIVATE ${PM_CFLAGS} ${PM_COV})
target_link_libraries(test_c PRIVATE peakmom_core)
set_target_properties(test_c PROPERTIES LINKER_LANGUAGE Fortran)
target_link_options(test_c PRIVATE ${PM_COV} $<${PM_WIN}:-static> $<$<Fortran_COMPILER_ID:IntelLLVM>:-nofor-main>)
add_test(NAME c COMMAND test_c)

# make memcheck: the baseline test programs under valgrind, one process per check so that
# ctest -j spreads a suite over the cores; label memcheck, which the test presets leave out.
find_program(PM_VALGRIND valgrind)
if(PM_VALGRIND)
  set(PM_VG ${PM_VALGRIND} -q --error-exitcode=1)
  add_test(NAME memcheck.accuracy COMMAND ${PM_VG} $<TARGET_FILE:test_accuracy_peakmom>
    ${CMAKE_CURRENT_SOURCE_DIR}/test)
  add_test(NAME memcheck.c COMMAND ${PM_VG} $<TARGET_FILE:test_c>)
  set(PM_MEMCHECK memcheck.accuracy memcheck.c)
  foreach(t ${PM_THEMES})
    foreach(c ${PM_CHECKS_${t}})
      add_test(NAME memcheck.${t}.${c} COMMAND ${PM_VG} $<TARGET_FILE:test_${t}_peakmom> ${c})
      list(APPEND PM_MEMCHECK memcheck.${t}.${c})
    endforeach()
  endforeach()
  set_tests_properties(${PM_MEMCHECK} PROPERTIES LABELS memcheck SKIP_RETURN_CODE 77)
endif()

# The tutorial of ../docs/peakmom.tex in C, C++, Fortran, Python and Octave (MATLAB: mex
# -output peakmom peakmom_mex.c): the same plate, the same RCS.
add_executable(example_c examples/plate.c)
target_compile_options(example_c PRIVATE ${PM_CFLAGS})
target_include_directories(example_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(example_c PRIVATE peakmom $<$<NOT:${PM_WIN}>:m>)
add_executable(example_f peakmom.f90 examples/plate.f90)
target_compile_options(example_f PRIVATE ${PM_FSTD})
target_link_libraries(example_f PRIVATE peakmom)
target_link_options(example_f PRIVATE ${PM_FLINK})
add_test(NAME example_c COMMAND example_c)
add_test(NAME example_f COMMAND example_f)
set(PM_EXAMPLES example_c example_f)
include(CheckLanguage)
check_language(CXX)
if(CMAKE_CXX_COMPILER)
  enable_language(CXX)
  add_executable(example_cpp examples/plate.cpp)
  target_compile_options(example_cpp PRIVATE -std=c++11 -O2 -Wall -Wextra -Wpedantic -Werror)
  target_include_directories(example_cpp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(example_cpp PRIVATE peakmom)
  add_test(NAME example_cpp COMMAND example_cpp)
  list(APPEND PM_EXAMPLES example_cpp)
endif()
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  add_test(NAME example_py COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/examples/plate.py)
  list(APPEND PM_EXAMPLES example_py)
endif()
find_program(PM_MKOCTFILE mkoctfile)
find_program(PM_OCTAVE octave-cli)
if(PM_MKOCTFILE AND PM_OCTAVE)
  execute_process(COMMAND ${PM_OCTAVE} --norc --quiet --eval "disp(OCTAVE_VERSION)"
    OUTPUT_VARIABLE PM_OCTAVE_VERSION OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(PM_OCTAVE_VERSION VERSION_LESS 8.4)
    message(STATUS "Octave ${PM_OCTAVE_VERSION} below 8.4 (interleaved complex API): gateway not built")
  endif()
endif()
if(PM_MKOCTFILE AND PM_OCTAVE AND PM_OCTAVE_VERSION VERSION_GREATER_EQUAL 8.4)
  set(PM_MEX ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/peakmom.mex)
  # mkoctfile keeps the distribution's CFLAGS and appends these; -Werror in CI only
  add_custom_command(OUTPUT ${PM_MEX} DEPENDS peakmom_mex.c
    COMMAND ${PM_MKOCTFILE} --mex -R2018a -Wall -Wextra $<$<BOOL:$ENV{CI}>:-Werror>
      -o ${PM_MEX} ${CMAKE_CURRENT_SOURCE_DIR}/peakmom_mex.c
    COMMAND ${CMAKE_COMMAND} -E copy ${PM_MEX} ${CMAKE_CURRENT_SOURCE_DIR}/../lib/peakmom.mex)
  add_custom_target(peakmom_mex ALL DEPENDS ${PM_MEX})
  add_test(NAME example_octave COMMAND ${PM_OCTAVE} --norc --quiet --eval
    "addpath('${CMAKE_RUNTIME_OUTPUT_DIRECTORY}'); addpath('${CMAKE_CURRENT_SOURCE_DIR}/examples'); plate")
  list(APPEND PM_EXAMPLES example_octave)
  add_test(NAME build_mex COMMAND ${PM_OCTAVE} --norc --quiet --eval "addpath('${CMAKE_CURRENT_SOURCE_DIR}'); \
build_mex; addpath('${CMAKE_CURRENT_SOURCE_DIR}/../lib'); disp(peakmom('version'))")
  set_tests_properties(build_mex PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
    PASS_REGULAR_EXPRESSION "${PROJECT_VERSION_MAJOR} +${PROJECT_VERSION_MINOR} +${PROJECT_VERSION_PATCH}")
endif()
set_tests_properties(${PM_EXAMPLES} PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
  PASS_REGULAR_EXPRESSION "0 deg[)] = +10[.]229")
if(Python3_FOUND)
  set_property(TEST example_py APPEND PROPERTY ENVIRONMENT PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR})
endif()

# Install: the libraries the host can build, the C header, the Fortran interface as source
# and as the compiled module peakmom.mod, the Python package peakmom in the directory of the
# libraries, which its loader searches, the package config (find_package(peakmom) gives the
# target peakmom::peakmom) and peakmom.pc for pkg-config.
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
add_library(peakmom_mod OBJECT peakmom.f90)
target_compile_options(peakmom_mod PRIVATE ${PM_FSTD})
set_target_properties(peakmom_mod PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_api)
install(TARGETS ${PM_INSTALL} EXPORT peakmomTargets LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES peakmom.h ${CMAKE_BINARY_DIR}/mod_api/peakmom.mod DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES peakmom.f90 DESTINATION ${CMAKE_INSTALL_DATADIR}/peakmom)
install(FILES peakmom.py DESTINATION $<IF:${PM_WIN},${CMAKE_INSTALL_BINDIR},${CMAKE_INSTALL_LIBDIR}>/peakmom
  RENAME __init__.py)
install(EXPORT peakmomTargets NAMESPACE peakmom:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/peakmom)
file(WRITE ${CMAKE_BINARY_DIR}/peakmomConfig.cmake
  "include(\${CMAKE_CURRENT_LIST_DIR}/peakmomTargets.cmake)\n"
  "set_target_properties(peakmom::peakmom PROPERTIES INTERFACE_INCLUDE_DIRECTORIES"
  " \${CMAKE_CURRENT_LIST_DIR}/../../../${CMAKE_INSTALL_INCLUDEDIR})\n")
write_basic_package_version_file(${CMAKE_BINARY_DIR}/peakmomConfigVersion.cmake COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_BINARY_DIR}/peakmomConfig.cmake ${CMAKE_BINARY_DIR}/peakmomConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/peakmom)
file(GENERATE OUTPUT ${CMAKE_BINARY_DIR}/peakmom.pc CONTENT "prefix=\${pcfiledir}/../..
libdir=\${prefix}/${CMAKE_INSTALL_LIBDIR}
includedir=\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}

Name: peakmom
Description: Galerkin Method-of-Moments integrals for flat triangles
Version: ${PROJECT_VERSION}
Cflags: -I\${includedir}
Libs: -L\${libdir} -l$<TARGET_LINKER_FILE_BASE_NAME:peakmom>
")
install(FILES ${CMAKE_BINARY_DIR}/peakmom.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
# -lpeakmom finds peakmom.dll.a on Windows and lib<name>.so (.dylib) elsewhere: a link to it.
if(NOT WIN32)
  install(CODE "file(CREATE_LINK $<TARGET_FILE_NAME:peakmom> \$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/\
${CMAKE_INSTALL_LIBDIR}/lib$<TARGET_LINKER_FILE_BASE_NAME:peakmom>${CMAKE_SHARED_LIBRARY_SUFFIX} SYMBOLIC)")
endif()

# The install tree in build/<preset>/inst: the tutorial programs built against it with
# find_package and with pkg-config (examples/CMakeLists.txt), its Python package imported
# from there alone.
add_test(NAME install COMMAND ${CMAKE_COMMAND} --install ${CMAKE_BINARY_DIR}
  --prefix ${CMAKE_BINARY_DIR}/inst --config $<CONFIG>)
add_test(NAME consumer COMMAND ${CMAKE_CTEST_COMMAND} --build-and-test
  ${CMAKE_CURRENT_SOURCE_DIR}/examples ${CMAKE_BINARY_DIR}/consumer --build-generator ${CMAKE_GENERATOR}
  --build-makeprogram ${CMAKE_MAKE_PROGRAM} --build-options -DCMAKE_PREFIX_PATH=${CMAKE_BINARY_DIR}/inst -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
  -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER} --test-command ${CMAKE_CTEST_COMMAND}
  --output-on-failure)
set_tests_properties(install PROPERTIES FIXTURES_SETUP inst)
set_tests_properties(consumer PROPERTIES FIXTURES_REQUIRED inst)
if(Python3_FOUND)
  set(PM_PYDIR ${CMAKE_BINARY_DIR}/inst/$<IF:${PM_WIN},${CMAKE_INSTALL_BINDIR},${CMAKE_INSTALL_LIBDIR}>)
  add_test(NAME install_py COMMAND Python3::Interpreter -c "import os, sys; \
os.environ.pop('PEAKMOM_DLL', None); import peakmom as pm; \
assert os.path.samefile(os.path.dirname(pm.dll_path), sys.argv[1]), pm.dll_path; \
print(*pm.version(), sep='.')" ${PM_PYDIR})
  set_tests_properties(install_py PROPERTIES FIXTURES_REQUIRED inst ENVIRONMENT PYTHONPATH=${PM_PYDIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/inst PASS_REGULAR_EXPRESSION "^${PROJECT_VERSION}")
endif()
