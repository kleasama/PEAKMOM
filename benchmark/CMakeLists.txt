# Examples and benchmarks; added by kernel/CMakeLists.txt (same build, same ctest).  From there:
# target peakmom; PM_CFLAGS, PM_FSTD, PM_FLINK, PM_CL, PM_WIN, PM_LIB; Python3, OpenMP, PM_OCTAVE,
# PM_OCTAVE_VERSION
set(K ${PROJECT_SOURCE_DIR})
set(PM_EX ${CMAKE_CURRENT_SOURCE_DIR}/examples)

# ---- Examples: one plate, one RCS in C, C++, Fortran, Python, Octave
add_executable(example_c ${PM_EX}/plate.c)
target_compile_options(example_c PRIVATE ${PM_CFLAGS})
target_include_directories(example_c PRIVATE ${K})
target_link_libraries(example_c PRIVATE peakmom $<$<NOT:${PM_WIN}>:m>
  $<$<TARGET_EXISTS:OpenMP::OpenMP_C>:OpenMP::OpenMP_C>)
add_executable(example_f ${K}/peakmom.f90 ${PM_EX}/plate.f90)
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
  add_executable(example_cpp ${PM_EX}/plate.cpp)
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
  add_test(NAME example_py COMMAND Python3::Interpreter ${PM_EX}/plate.py)
  list(APPEND PM_EXAMPLES example_py)
endif()
if(PM_OCTAVE_VERSION VERSION_GREATER_EQUAL 8.4)
  set(PM_PATH "addpath('${CMAKE_RUNTIME_OUTPUT_DIRECTORY}'); addpath('${PM_EX}');")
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
  # Python suites: name, script, time of one thread in the CI job linux [s].  COST: ctest starts the longest first,
  # so no long suite ends alone.  Exit 77: skip (a package is missing).
  # Label slow: these suites only; not in the coverage preset.
  foreach(q
      "model_sheets mom_core/test_sheets 540"       "layered sphere/test_layered 485"
      "mesh_gmsh mesh_core/test_mesh 485"           "model_junctions mom_core/test_junctions 450"
      "model_faces mom_core/test_faces 400"         "patch patch/test_inset 170"
      "model_ports mom_core/test_ports 150"         "model_core mom_core/test_core 130"
      "mesh mesh_core/test_case 125"                "yagi yagi/test_yagi 95"
      "engine mom_core/test_engine 65"              "model_sources mom_core/test_sources 60"
      "report mom_core/test_report 45"              "pifa pifa/test_conformal 40"
      "benchmark sphere/test_icosphere 35"          "wizard sphere/test_wizard 30"
      "model_view mom_core/test_view 2"             "model_media mom_core/test_media 1")
    separate_arguments(q)
    list(GET q 0 name)
    list(GET q 1 script)
    list(GET q 2 cost)
    add_test(NAME ${name} COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/${script}.py)
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "PEAKMOM_DLL=$<TARGET_FILE:peakmom>"
      SKIP_RETURN_CODE 77 LABELS slow COST ${cost})
  endforeach()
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
