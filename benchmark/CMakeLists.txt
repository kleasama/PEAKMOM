# Examples and benchmarks; added by kernel/CMakeLists.txt (shared flags, ctest)
set(K ${PROJECT_SOURCE_DIR})
set(E ${CMAKE_CURRENT_SOURCE_DIR}/examples)

# ---- Examples: one plate, one RCS in C, C++, Fortran, Python, Octave
add_executable(example_c ${E}/plate.c)
target_compile_options(example_c PRIVATE ${PM_CFLAGS})
target_include_directories(example_c PRIVATE ${K})
target_link_libraries(example_c PRIVATE peakmom $<$<NOT:${PM_WIN}>:m>
  $<$<TARGET_EXISTS:OpenMP::OpenMP_C>:OpenMP::OpenMP_C>)
add_executable(example_f ${K}/peakmom.f90 ${E}/plate.f90)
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
  add_executable(example_cpp ${E}/plate.cpp)
  if(PM_CL)
    target_compile_options(example_cpp PRIVATE /std:c++14 /O2 /W4 /WX)
  else()
    target_compile_options(example_cpp PRIVATE -std=c++11 -O2 -Wall -Wextra -Wpedantic -Werror)
  endif()
  target_include_directories(example_cpp PRIVATE ${K})
  target_link_libraries(example_cpp PRIVATE peakmom)
  add_test(NAME example_cpp COMMAND example_cpp)
  list(APPEND PM_EXAMPLES example_cpp)
endif()
if(Python3_FOUND)
  add_test(NAME example_py COMMAND Python3::Interpreter ${E}/plate.py)
  list(APPEND PM_EXAMPLES example_py)
endif()
if(PM_OCTAVE_VERSION VERSION_GREATER_EQUAL 8.4)
  set(PM_PATH "addpath('${CMAKE_RUNTIME_OUTPUT_DIRECTORY}'); addpath('${E}');")
  add_test(NAME example_octave COMMAND ${PM_OCTAVE} --norc --quiet --eval "${PM_PATH} plate")
  list(APPEND PM_EXAMPLES example_octave)
  add_test(NAME gateway_curved COMMAND ${PM_OCTAVE} --norc --quiet --eval "${PM_PATH} curved")
  set_tests_properties(gateway_curved PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
    PASS_REGULAR_EXPRESSION "curved gateway: 1")
endif()
set_tests_properties(${PM_EXAMPLES} PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
  PASS_REGULAR_EXPRESSION "0 deg[)] = +10[.]229")
if(Python3_FOUND)
  set_property(TEST example_py APPEND PROPERTY ENVIRONMENT PYTHONPATH=${K})
  # exit 77 (skip) without SciPy
  add_test(NAME benchmark COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/sphere/icosphere.py --check)
  set_tests_properties(benchmark PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>" SKIP_RETURN_CODE 77)
  add_test(NAME engine COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/mom_core/test_engine.py)
  set(PM_MODEL core faces junctions media ports sheets sources view)          # one suite per module of mom_core
  foreach(t ${PM_MODEL})
    add_test(NAME model_${t} COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/mom_core/test_${t}.py)
  endforeach()
  list(TRANSFORM PM_MODEL PREPEND model_)
  add_test(NAME report COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/mom_core/test_report.py)
  add_test(NAME layered COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/sphere/test_layered.py)
  add_test(NAME wizard COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/sphere/test_wizard.py)
  add_test(NAME pifa COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/pifa/test_conformal.py)
  add_test(NAME patch COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/patch/test_inset.py)
  add_test(NAME yagi COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/yagi/test_yagi.py)
  add_test(NAME mesh COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/mesh_core/test_case.py)
  add_test(NAME mesh_gmsh COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/mesh_core/test_mesh.py)
  set_tests_properties(engine ${PM_MODEL} report layered wizard pifa patch yagi mesh mesh_gmsh PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
    SKIP_RETURN_CODE 77)
  # slow: SciPy or gmsh suites, minutes in a coverage build; the coverage preset leaves them out
  set_tests_properties(benchmark engine ${PM_MODEL} report layered wizard pifa patch yagi mesh mesh_gmsh
    PROPERTIES LABELS slow)
endif()

# ---- C engine: peakmom_bench beside peakmom (engine.py looks there first) and in lib/; OpenMP if found
add_library(peakmom_bench MODULE mom_core/engine.c)
# library suffix: macOS MODULE default is .so, engine.py wants .dylib
set_target_properties(peakmom_bench PROPERTIES PREFIX "" SUFFIX ${CMAKE_SHARED_LIBRARY_SUFFIX}
  LIBRARY_OUTPUT_DIRECTORY $<TARGET_FILE_DIR:peakmom>)
target_compile_options(peakmom_bench PRIVATE ${PM_CFLAGS})
target_link_libraries(peakmom_bench PRIVATE $<$<NOT:${PM_WIN}>:m>
  $<$<TARGET_EXISTS:OpenMP::OpenMP_C>:OpenMP::OpenMP_C>)
# Intel on Windows: OpenMP DLL beside it (Python does not search PATH)
if(PM_CL AND OpenMP_C_FOUND)
  get_filename_component(PM_CC_DIR ${CMAKE_C_COMPILER} DIRECTORY)
  find_file(PM_OMP_DLL libiomp5md.dll HINTS ${PM_CC_DIR} ${PM_CC_DIR}/../redist/intel64_win/compiler
    REQUIRED)
  add_custom_command(TARGET peakmom_bench POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy ${PM_OMP_DLL} $<TARGET_FILE_DIR:peakmom_bench>)
endif()
add_custom_command(TARGET peakmom_bench POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:peakmom_bench> ${PM_OMP_DLL} ${PM_LIB})
