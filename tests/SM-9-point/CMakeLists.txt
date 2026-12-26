cmake_minimum_required(VERSION 3.18)
project(hepcat_sm_nine_point LANGUAGES C CXX)

add_subdirectory(../../csource native EXCLUDE_FROM_ALL)
add_executable(hepcat-sm-nine-point ../SM-7-point/construct.cpp)
target_compile_definitions(hepcat-sm-nine-point PRIVATE HEPCAT_SM_NINE_POINT)
target_link_libraries(hepcat-sm-nine-point PRIVATE hepcat_reduce)

add_executable(hepcat-sm-nine-residues check-residues.cpp)
target_link_libraries(hepcat-sm-nine-residues PRIVATE hepcat_reduce)

enable_testing()
add_executable(hepcat-sm-nine-zero-color zero-color.cpp)
target_link_libraries(hepcat-sm-nine-zero-color PRIVATE hepcat_reduce)
add_test(NAME zero_color_factor COMMAND hepcat-sm-nine-zero-color
         "${CMAKE_CURRENT_SOURCE_DIR}/../../models")
add_executable(hepcat-sm-nine-ordered-factor ordered-factor.cpp)
target_link_libraries(hepcat-sm-nine-ordered-factor PRIVATE hepcat_reduce)
add_test(NAME ordered_fermion_factor COMMAND hepcat-sm-nine-ordered-factor
         "${CMAKE_CURRENT_SOURCE_DIR}/../../models")
