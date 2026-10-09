# The tutorial programs built against an installed PEAKMOM through find_package and, when
# pkg-config is found, through peakmom.pc: cmake -S kernel/examples -B <dir>
# -DCMAKE_PREFIX_PATH=<prefix>.
cmake_minimum_required(VERSION 3.22)
project(peakmom_examples LANGUAGES C Fortran)
find_package(peakmom 1.2 REQUIRED)
set(PM_VIA peakmom::peakmom)
find_package(PkgConfig)
if(PKG_CONFIG_FOUND)
  pkg_check_modules(PM REQUIRED IMPORTED_TARGET peakmom)
  list(APPEND PM_VIA PkgConfig::PM)
endif()
enable_testing()
foreach(via ${PM_VIA})
  string(MAKE_C_IDENTIFIER ${via} id)
  add_executable(plate_c_${id} plate.c)
  add_executable(plate_f_${id} plate.f90)
  set_target_properties(plate_f_${id} PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/${id})
  target_link_options(plate_f_${id} PRIVATE
    $<$<PLATFORM_ID:Windows>:-static-libgcc -static-libgfortran -static-libquadmath>)
  foreach(t plate_c_${id} plate_f_${id})
    target_link_libraries(${t} PRIVATE ${via} $<$<NOT:$<PLATFORM_ID:Windows>>:m>)
    add_test(NAME ${t} COMMAND ${t})
    set_tests_properties(${t} PROPERTIES PASS_REGULAR_EXPRESSION "0 deg[)] = +10[.]229")
    if(WIN32)  # the DLL sits in <prefix>/bin
      set_tests_properties(${t} PROPERTIES
        ENVIRONMENT_MODIFICATION PATH=path_list_prepend:$<TARGET_FILE_DIR:peakmom::peakmom>)
    endif()
  endforeach()
endforeach()
