# Compare all three channels with one final gluon on the physical grid.
cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(src "${HEPCAT_BUILD}/gluon-current-spinas-${run}")
function(checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "Three-gluon current SPINAS failure (${result}) in ${ARGV}")
    endif()
endfunction()

checked("${EXPORTER}" "${root}/models" gluon-current --spinas "${src}")
file(GLOB wl "${src}/formulas/*.wl")
list(LENGTH wl count)
if(NOT count EQUAL 96)
    message(FATAL_ERROR "Missing pair formulas, expected two color coefficients for each of 48 linear spin slots")
endif()
foreach(path IN LISTS wl)
    string(REGEX REPLACE "\\.wl$" ".tex" tex "${path}")
    file(SIZE "${tex}" bytes)
    if(bytes LESS 1)
        message(FATAL_ERROR "Empty pair formula ${tex}")
    endif()
endforeach()
file(APPEND "${src}/CMakeLists.txt"
    "\nadd_executable(compare \"${CMAKE_CURRENT_LIST_DIR}/sm-gluon-current.cpp\")\n"
    "target_compile_definitions(compare PRIVATE CHECK_SPINAS_GLUON_CURRENT)\n"
    "target_link_libraries(compare PRIVATE pair-core)\n")
checked("${CMAKE_COMMAND}" -S "${src}" -B "${src}/build" -DCMAKE_BUILD_TYPE=Release
    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
checked("${CMAKE_COMMAND}" --build "${src}/build" --parallel 2)
checked("${src}/build/pair-run" "${root}/models")
set(compare "${src}/build/compare")
checked("${compare}" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
# Keep failed exports for diagnosis. Remove only this successful test run.
file(REMOVE_RECURSE "${src}")
