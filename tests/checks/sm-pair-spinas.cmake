# Build and exercise both exported projects like a C++ client.
cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(work "${HEPCAT_BUILD}/pair-spinas-${run}")
function(run_checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "Pair SPINAS command failed (${result}): ${ARGV}")
    endif()
endfunction()

foreach(mode IN ITEMS physical massless)
    set(src "${work}/${mode}")
    set(build "${src}/build")
    set(flag --spinas)
    set(hepcat "-DHEPCAT_ROOT=${root}")
    if(mode STREQUAL "massless")
        set(flag --spinas-massless)
        set(hepcat "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
    endif()

    run_checked("${EXPORTER}" "${root}/models" pairs "${flag}" "${src}")
    file(APPEND "${src}/CMakeLists.txt"
        "\nadd_executable(verify \"${CMAKE_CURRENT_LIST_DIR}/sm-pair-spinas.cpp\")\n"
        "target_link_libraries(verify PRIVATE pair-core)\n")
    run_checked("${CMAKE_COMMAND}" -S "${src}" -B "${build}" -DCMAKE_BUILD_TYPE=Release
        "-DSPINAS_ROOT=${SPINAS_ROOT}" "${hepcat}")
    run_checked("${CMAKE_COMMAND}" --build "${build}" --parallel 2)
    if(mode STREQUAL "massless")
        run_checked("${build}/pair-run" "${root}/models" 500 0.3 8)
    else()
        if(EXISTS "${src}/pair_nlo.hpp")
            message(FATAL_ERROR "Unexpected benchmark output in the massive-beam project")
        endif()
        run_checked("${build}/pair-run" 500 0.3)
    endif()
    run_checked("${build}/verify" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
endforeach()

# Preserve failed runs for diagnosis, discard successful generated projects.
file(REMOVE_RECURSE "${work}")
