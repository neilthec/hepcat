cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(src "${HEPCAT_BUILD}/two-spinas-${run}")
function(checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "Two-point SPINAS failure (${result}) in ${ARGV}")
    endif()
endfunction()
checked("${EXPORTER}" "${root}/models" two --spinas "${src}")
file(GLOB wl "${src}/formulas/*.wl")
list(LENGTH wl count)
if(NOT count EQUAL 59)
    message(FATAL_ERROR "Incomplete two-point formula inventory")
endif()
foreach(path IN LISTS wl)
    string(REGEX REPLACE "\\.wl$" ".tex" tex "${path}")
    file(SIZE "${tex}" bytes)
    if(bytes LESS 1)
        message(FATAL_ERROR "Empty formula ${tex}")
    endif()
endforeach()
file(APPEND "${src}/CMakeLists.txt"
    "\nadd_executable(verify \"${CMAKE_CURRENT_LIST_DIR}/sm-two-point-spinas.cpp\")\n"
    "target_link_libraries(verify PRIVATE two-core)\n"
    "add_executable(exchange \"${CMAKE_CURRENT_LIST_DIR}/sm-gluon-cut.cpp\")\n"
    "target_compile_definitions(exchange PRIVATE CHECK_SPINAS_TWO)\n"
    "target_link_libraries(exchange PRIVATE two-core)\n"
    "add_executable(independent \"${CMAKE_CURRENT_LIST_DIR}/model-two-reference/check.cpp\")\n"
    "target_compile_definitions(independent PRIVATE CHECK_SPINAS_TWO)\n"
    "target_link_libraries(independent PRIVATE two-core)\n")
checked("${CMAKE_COMMAND}" -S "${src}" -B "${src}/build" -DCMAKE_BUILD_TYPE=Release
    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
checked("${CMAKE_COMMAND}" --build "${src}/build" --parallel 2)
checked("${src}/build/two-run" "${root}/models")
checked("${src}/build/verify" "${root}/models")
checked("${src}/build/exchange" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}/gluon-cut-madloop/gauge.csv")
checked("${src}/build/independent" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}/model-two-reference/two.csv")
file(REMOVE_RECURSE "${src}")
