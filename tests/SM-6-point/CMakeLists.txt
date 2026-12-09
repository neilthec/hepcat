cmake_minimum_required(VERSION 3.18)
project(hepcat_sm_six_point LANGUAGES C CXX)

add_subdirectory(../../csource native EXCLUDE_FROM_ALL)
add_executable(hepcat-sm-six-point construct.cpp)
target_link_libraries(hepcat-sm-six-point PRIVATE hepcat_reduce)

add_executable(hepcat-sm-six-validate validate-family.cpp)
target_link_libraries(hepcat-sm-six-validate PRIVATE hepcat_reduce)
