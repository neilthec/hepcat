# Compare all four-gluon channels on the physical grid.
cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(src "${HEPCAT_BUILD}/four-gluon-spinas-${run}")
function(checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "Four-gluon scattering SPINAS failure (${result}) in ${ARGV}")
    endif()
endfunction()

checked("${EXPORTER}" "${root}/models" four-gluon --spinas "${src}")
file(GLOB wl "${src}/formulas/*.wl")
list(LENGTH wl count)
if(NOT count EQUAL 96)
    message(FATAL_ERROR "Missing pair formulas, expected 48 Born and 48 loop expressions")
endif()
foreach(path IN LISTS wl)
    string(REGEX REPLACE "\\.wl$" ".tex" tex "${path}")
    file(SIZE "${tex}" bytes)
    if(bytes LESS 1)
        message(FATAL_ERROR "Empty pair formula ${tex}")
    endif()
endforeach()
file(APPEND "${src}/CMakeLists.txt"
    "\nadd_executable(spin-check \"${CMAKE_CURRENT_LIST_DIR}/sm-four-gluon.cpp\")\n"
    "target_compile_definitions(spin-check PRIVATE CHECK_SPINAS_FOUR_GLUON)\n"
    "target_link_libraries(spin-check PRIVATE pair-core)\n")
checked("${CMAKE_COMMAND}" -S "${src}" -B "${src}/build" -DCMAKE_BUILD_TYPE=Release
    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
checked("${CMAKE_COMMAND}" --build "${src}/build" --parallel 2)
checked("${src}/build/pair-run" "${root}/models")
set(compare "${src}/build/spin-check")
checked("${compare}" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
# Keep failed exports for diagnosis. Remove only this successful test run.
file(REMOVE_RECURSE "${src}")
