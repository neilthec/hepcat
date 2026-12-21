# Build the unmodified headers of every fixed channel and scale. Share
# one SPINAS core to avoid building the same library 42 times.
cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(src "${HEPCAT_BUILD}/charged-pair-full-spinas-${run}")
function(checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "Charged pair SPINAS failure (${result}) in ${ARGV}")
    endif()
endfunction()

checked("${EXPORTER}" "${root}/models" --export "${src}")
set(first "${src}/snapshot_0")
file(APPEND "${first}/CMakeLists.txt"
    "\nadd_executable(compare \"${CMAKE_CURRENT_LIST_DIR}/sm-charged-pair-full.cpp\")\n"
    "target_compile_definitions(compare PRIVATE CHECK_SPINAS_CHARGED_GRID)\n"
    "target_include_directories(compare PRIVATE \"${src}\")\n"
    "target_link_libraries(compare PRIVATE pair-core)\n")
checked("${CMAKE_COMMAND}" -S "${first}" -B "${src}/build" -DCMAKE_BUILD_TYPE=Release
    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
checked("${CMAKE_COMMAND}" --build "${src}/build" --target compare --parallel 1)
checked("${src}/build/compare" "${root}/models" --compare
    "${CMAKE_CURRENT_LIST_DIR}/charged-pair-full-reference"
    "${CMAKE_CURRENT_LIST_DIR}/charged-pair-full-madloop")
# Keep a failed project for diagnostics.
file(REMOVE_RECURSE "${src}")
