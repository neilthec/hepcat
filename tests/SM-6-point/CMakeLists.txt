cmake_minimum_required(VERSION 3.18)
project(hepcat_sm_six_point LANGUAGES C CXX)

add_subdirectory(../../csource native EXCLUDE_FROM_ALL)
add_executable(hepcat-sm-six-point construct.cpp)
target_link_libraries(hepcat-sm-six-point PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-six-point SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

add_executable(hepcat-sm-physical-sewing ../SM-5-point/physical-sewing.cpp)
target_link_libraries(hepcat-sm-physical-sewing PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-physical-sewing SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

add_executable(hepcat-sm-physical-model physical-model.cpp)
target_link_libraries(hepcat-sm-physical-model PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-physical-model SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

foreach(tool IN ITEMS compact-model compact-six)
    add_executable(hepcat-sm-${tool} EXCLUDE_FROM_ALL ${tool}.cpp)
    target_link_libraries(hepcat-sm-${tool} PRIVATE hepcat_reduce)
    target_include_directories(hepcat-sm-${tool} SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
endforeach()

add_executable(hepcat-sm-six-validate validate-family.cpp)
target_link_libraries(hepcat-sm-six-validate PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-six-validate SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

add_executable(hepcat-sm-six-transverse validate-transverse.cpp)
target_link_libraries(hepcat-sm-six-transverse PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-six-transverse SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
add_executable(hepcat-sm-six-predict-transverse predict-transverse.cpp)
target_link_libraries(hepcat-sm-six-predict-transverse PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-six-predict-transverse SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

add_executable(hepcat-sm-six-replay-transverse replay-transverse.cpp)
target_link_libraries(hepcat-sm-six-replay-transverse PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-six-replay-transverse SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

# Optional independent CalcHEP comparison for the numerical transverse pilot.
if(CALCHEP_ROOT AND EXISTS "${CALCHEP_ROOT}/lib/dynamic_vp.a")
    include("${CMAKE_CURRENT_SOURCE_DIR}/../../source/internal/export/calchep-validation-aux.cmake")
    add_executable(hepcat-sm-six-transverse-ch reference-transverse-ch.cpp "${CALCHEP_ROOT}/include/VandPgate.c")
    target_compile_features(hepcat-sm-six-transverse-ch PRIVATE cxx_std_17)
    target_include_directories(hepcat-sm-six-transverse-ch PRIVATE ../../source/internal/export
        "${CALCHEP_ROOT}/include" "${CALCHEP_ROOT}/c_source/dynamicME/include" "${CALCHEP_ROOT}/c_source/ntools/include")
    target_link_libraries(hepcat-sm-six-transverse-ch PRIVATE
        "${CALCHEP_ROOT}/lib/dynamic_vp.a" "${CALCHEP_ROOT}/lib/dynamic_me.a" "${CALCHEP_ROOT}/lib/num_c.a"
        "${CALCHEP_ROOT}/lib/servNoX11.a" "${CALCHEP_ROOT}/lib/serv.a" hepcat_calchep_validation_aux
        "${CALCHEP_ROOT}/lib/libSLHAplus.a" "${CALCHEP_ROOT}/lib/dummy.a" "${CALCHEP_ROOT}/lib/ntools.a"
        ${CMAKE_DL_LIBS} m pthread)
    set_target_properties(hepcat-sm-six-transverse-ch PROPERTIES BUILD_RPATH "${CALCHEP_ROOT}/lib")
endif()
