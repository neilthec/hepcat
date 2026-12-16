cmake_minimum_required(VERSION 3.18)
project(hepcat_sm_eight_point LANGUAGES C CXX)

add_subdirectory(../../csource native EXCLUDE_FROM_ALL)
add_executable(hepcat-sm-eight-point ../SM-7-point/construct.cpp)
target_compile_definitions(hepcat-sm-eight-point PRIVATE HEPCAT_SM_EIGHT_POINT)
target_link_libraries(hepcat-sm-eight-point PRIVATE hepcat_reduce)

add_executable(hepcat-sm-eight-residues check-residues.cpp)
target_link_libraries(hepcat-sm-eight-residues PRIVATE hepcat_reduce)
