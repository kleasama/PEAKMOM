cmake_minimum_required(VERSION 3.21)
project(peakmom VERSION 1.2.0 LANGUAGES Fortran C)

find_package(Threads REQUIRED)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)
set(PM_MARCH "" CACHE STRING "-march target (e.g. x86-64-v3 for AVX2/FMA); empty: portable baseline")
option(PM_V3 "Also build peakmom_v3 for AVX2/FMA, chosen at load time when the CPU supports it" ON)
option(PM_V4 "Also build peakmom_v4 for AVX-512 (x86-64-v4), chosen at load time before v3" ON)
option(PM_PROFILE "Also build profile_peakmom, one sampled fill for validation/profile.py" OFF)
option(PM_COVERAGE "Instrument the baseline library and its tests for gcov" OFF)
set(PM_WIN $<PLATFORM_ID:Windows>)
set(PM_ARCH $<$<BOOL:${PM_MARCH}>:-march=${PM_MARCH}>)
set(PM_COV $<$<BOOL:${PM_COVERAGE}>:--coverage>)
set(PM_FFLAGS -std=f2018 -ffree-line-length-90 -frecursive -fstack-arrays -Wall -Wextra -Wpedantic -Werror
  $<$<CONFIG:Release>:-O3 -fno-tree-loop-distribute-patterns>
  $<$<CONFIG:Debug>:-O0 -g -fcheck=all -fbacktrace>)
set(PM_CFLAGS -std=gnu11 -O2 -Wall -Wextra -Wpedantic -Werror)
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
file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../lib)

# 1 in <out> when the host runs the instruction set <level> (x86-64-v3 or v4), so that the
# suites of a library are registered only where they can run.
function(pm_host_runs level out)
  include(CheckCSourceRuns)
  set(CMAKE_REQUIRED_FLAGS -march=${level})
  check_c_source_runs("int main(void){ double a[8] = {1}; double s = 0; int i;
    for (i = 0; i < 8; i++) s += a[i]*i; return s > 1e9; }" ${out})
  set(${out} ${${out}} PARENT_SCOPE)
endfunction()

# The library <name> from the sources compiled with the extra flags <arch>; its suites run
# when <runnable> is true.  The baseline library (cov true) carries the coverage flags.
function(pm_library name arch runnable cov)
  set(flags ${arch} $<$<BOOL:${cov}>:${PM_COV}>)
  add_library(${name}_core OBJECT ${PM_SOURCES})
  target_compile_options(${name}_core PRIVATE
    $<$<COMPILE_LANGUAGE:Fortran>:${PM_FFLAGS} ${flags}> $<$<COMPILE_LANGUAGE:C>:${PM_CFLAGS} ${flags}>)
  set_target_properties(${name}_core PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_${name}
    POSITION_INDEPENDENT_CODE ON)
  target_link_libraries(${name}_core PUBLIC Threads::Threads)
  add_library(${name} SHARED $<TARGET_OBJECTS:${name}_core> exports.def)
  set_target_properties(${name} PROPERTIES PREFIX "" OUTPUT_NAME_DEBUG ${name}_debug
    LINKER_LANGUAGE Fortran)
  target_link_libraries(${name} PRIVATE Threads::Threads)
  target_link_options(${name} PRIVATE ${flags}
    $<${PM_WIN}:-static-libgcc -static-libgfortran -static-libquadmath>
    $<$<NOT:${PM_WIN}>:-Wl,-z,nodelete>)
  # Copied under a temporary name and renamed: a process that has the old library loaded
  # keeps it instead of reading a half-written file.
  add_custom_command(TARGET ${name} POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:${name}>
      ${CMAKE_CURRENT_SOURCE_DIR}/../lib/$<TARGET_FILE_NAME:${name}>.tmp
    COMMAND ${CMAKE_COMMAND} -E rename ${CMAKE_CURRENT_SOURCE_DIR}/../lib/$<TARGET_FILE_NAME:${name}>.tmp
      ${CMAKE_CURRENT_SOURCE_DIR}/../lib/$<TARGET_FILE_NAME:${name}>)
  foreach(t accuracy api)
    add_executable(test_${t}_${name} test/test_${t}.f90)
    target_compile_options(test_${t}_${name} PRIVATE -std=f2018 -ffree-line-length-90 -O2 -Wall -Werror ${flags})
    set_target_properties(test_${t}_${name} PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_${name})
    target_link_libraries(test_${t}_${name} PRIVATE ${name}_core)
    target_link_options(test_${t}_${name} PRIVATE ${flags} $<${PM_WIN}:-static>)
  endforeach()
  if(runnable)
    add_test(NAME accuracy_${name} COMMAND test_accuracy_${name} ${CMAKE_CURRENT_SOURCE_DIR}/test)
    add_test(NAME api_${name} COMMAND test_api_${name})
  endif()
endfunction()

enable_testing()
pm_library(peakmom "${PM_ARCH}" ON ON)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
  if(PM_V3)
    pm_host_runs(x86-64-v3 PM_HOST_V3)
    pm_library(peakmom_v3 -march=x86-64-v3 "${PM_HOST_V3}" OFF)
  endif()
  if(PM_V4)
    pm_host_runs(x86-64-v4 PM_HOST_V4)
    pm_library(peakmom_v4 "-march=x86-64-v4;-mprefer-vector-width=256" "${PM_HOST_V4}" OFF)
    if(NOT PM_HOST_V4)
      message(STATUS "peakmom_v4 built for AVX-512; this host cannot run it, so its suites are left out")
    endif()
  endif()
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
  add_executable(profile_peakmom test/profile.f90 test/profile_sampler.c)
  target_compile_options(profile_peakmom PRIVATE -g
    $<$<COMPILE_LANGUAGE:Fortran>:-std=f2018 -ffree-line-length-90 -O2 -Wall -Wextra -Wpedantic -Werror>
    $<$<COMPILE_LANGUAGE:C>:${PM_CFLAGS}>)
  set_target_properties(profile_peakmom PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_pg)
  target_link_libraries(profile_peakmom PRIVATE peakmom_pg $<${PM_WIN}:winmm>)
  target_link_options(profile_peakmom PRIVATE $<${PM_WIN}:-static>)
endif()

add_executable(test_c test/test_c.c)
target_compile_options(test_c PRIVATE ${PM_CFLAGS} ${PM_COV})
target_link_libraries(test_c PRIVATE peakmom_core)
set_target_properties(test_c PROPERTIES LINKER_LANGUAGE Fortran)
target_link_options(test_c PRIVATE ${PM_COV} $<${PM_WIN}:-static>)
add_test(NAME c COMMAND test_c)

# The tutorial of ../docs/peakmom.tex in C, Fortran, Python and Octave (MATLAB: mex
# -output peakmom peakmom_mex.c): the same plate, the same RCS.
add_executable(example_c examples/plate.c)
target_compile_options(example_c PRIVATE ${PM_CFLAGS})
target_include_directories(example_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(example_c PRIVATE peakmom $<$<NOT:${PM_WIN}>:m>)
add_executable(example_f peakmom.f90 examples/plate.f90)
target_compile_options(example_f PRIVATE -std=f2018 -ffree-line-length-90 -Wall -Wextra -Wpedantic -Werror)
target_link_libraries(example_f PRIVATE peakmom)
target_link_options(example_f PRIVATE $<${PM_WIN}:-static-libgcc -static-libgfortran -static-libquadmath>)
add_test(NAME example_c COMMAND example_c)
add_test(NAME example_f COMMAND example_f)
set(PM_EXAMPLES example_c example_f)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  add_test(NAME example_py COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/examples/plate.py)
  list(APPEND PM_EXAMPLES example_py)
endif()
find_program(PM_MKOCTFILE mkoctfile)
find_program(PM_OCTAVE octave-cli)
if(PM_MKOCTFILE AND PM_OCTAVE)
  set(PM_MEX ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/peakmom.mex)
  add_custom_command(OUTPUT ${PM_MEX} DEPENDS peakmom_mex.c
    COMMAND ${CMAKE_COMMAND} -E env CPPFLAGS=-I. ${PM_MKOCTFILE} --mex -o ${PM_MEX} ${CMAKE_CURRENT_SOURCE_DIR}/peakmom_mex.c
    COMMAND ${CMAKE_COMMAND} -E copy ${PM_MEX} ${CMAKE_CURRENT_SOURCE_DIR}/../lib/peakmom.mex)
  add_custom_target(peakmom_mex ALL DEPENDS ${PM_MEX})
  add_test(NAME example_octave COMMAND ${PM_OCTAVE} --norc --quiet --eval
    "addpath('${CMAKE_RUNTIME_OUTPUT_DIRECTORY}'); addpath('${CMAKE_CURRENT_SOURCE_DIR}/examples'); plate")
  list(APPEND PM_EXAMPLES example_octave)
endif()
set_tests_properties(${PM_EXAMPLES} PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
  PASS_REGULAR_EXPRESSION "0 deg[)] = +10[.]229")

# Install: the libraries the host can build, the C header, the Fortran interface source
# and the Python module; find_package(peakmom) gives the target peakmom::peakmom.
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
set(PM_INSTALL peakmom)
foreach(v v3 v4)
  if(TARGET peakmom_${v})
    list(APPEND PM_INSTALL peakmom_${v})
  endif()
endforeach()
install(TARGETS ${PM_INSTALL} EXPORT peakmomTargets LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES peakmom.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES peakmom.f90 peakmom.py DESTINATION ${CMAKE_INSTALL_DATADIR}/peakmom)
install(EXPORT peakmomTargets NAMESPACE peakmom:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/peakmom)
file(WRITE ${CMAKE_BINARY_DIR}/peakmomConfig.cmake
  "include(\${CMAKE_CURRENT_LIST_DIR}/peakmomTargets.cmake)\n"
  "set_target_properties(peakmom::peakmom PROPERTIES INTERFACE_INCLUDE_DIRECTORIES"
  " \${CMAKE_CURRENT_LIST_DIR}/../../../${CMAKE_INSTALL_INCLUDEDIR})\n")
write_basic_package_version_file(${CMAKE_BINARY_DIR}/peakmomConfigVersion.cmake COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_BINARY_DIR}/peakmomConfig.cmake ${CMAKE_BINARY_DIR}/peakmomConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/peakmom)
