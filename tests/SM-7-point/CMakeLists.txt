cmake_minimum_required(VERSION 3.18)
project(hepcat_sm_seven_point LANGUAGES C CXX)

add_subdirectory(../../csource native EXCLUDE_FROM_ALL)
function(seven_point_driver target source)
    add_executable(${target} ${source})
    target_link_libraries(${target} PRIVATE hepcat_reduce)
    target_include_directories(${target} SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
endfunction()

seven_point_driver(hepcat-sm-seven-point construct.cpp)
seven_point_driver(hepcat-sm-seven-poles check-poles.cpp)
seven_point_driver(hepcat-sm-seven-gluon validate-gluon.cpp)
seven_point_driver(hepcat-sm-seven-residues check-residues.cpp)
