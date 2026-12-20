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

foreach(mode IN ITEMS physical photonic massless)
    set(src "${work}/${mode}")
    set(build "${src}/build")
    set(flag --spinas)
    set(hepcat "-DHEPCAT_ROOT=${root}")
    if(mode STREQUAL "massless")
        set(flag --spinas-massless)
    endif()
    if(NOT mode STREQUAL "physical")
        set(hepcat "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
    endif()

    run_checked("${EXPORTER}" "${root}/models" pairs "${flag}" "${src}")
    file(APPEND "${src}/CMakeLists.txt"
        "\nadd_executable(verify \"${CMAKE_CURRENT_LIST_DIR}/sm-pair-spinas.cpp\")\n"
        "target_link_libraries(verify PRIVATE pair-core)\n")
    if(mode STREQUAL "photonic")
        # The top comparison writes a second project for the opposite
        # charged-current orientation. Use its headers with the same core.
        set(bottom "${src}/bottom")
        file(APPEND "${src}/CMakeLists.txt"
            "add_executable(verify_bottom EXCLUDE_FROM_ALL \"${CMAKE_CURRENT_LIST_DIR}/sm-pair-spinas.cpp\")\n"
            "target_include_directories(verify_bottom BEFORE PRIVATE \"${bottom}\")\n"
            "target_link_libraries(verify_bottom PRIVATE pair-core)\n")
    endif()
    run_checked("${CMAKE_COMMAND}" -S "${src}" -B "${build}" -DCMAKE_BUILD_TYPE=Release
        "-DSPINAS_ROOT=${SPINAS_ROOT}" "${hepcat}")
    run_checked("${CMAKE_COMMAND}" --build "${build}" --parallel 2)
    if(mode STREQUAL "massless")
        run_checked("${build}/pair-run" "${root}/models" 500 0.3 8)
    else()
        if(EXISTS "${src}/pair_nlo.hpp")
            message(FATAL_ERROR "Unexpected benchmark output in the massive-beam project")
        endif()
        if(mode STREQUAL "photonic")
            run_checked("${build}/pair-run")
            run_checked("${build}/pair-run" --with-closed "${root}/models" 500 0.3 32)
            run_checked("${build}/pair-run" --ew "${root}/models" 500 0.3)
            run_checked("${build}/pair-run" --ew-rate "${root}/models" 500 32)
            run_checked("${build}/pair-run" --weak "${root}/models" 500 0.3)
            run_checked("${build}/pair-run" --weak-boxes "${root}/models" 500 0.3)
            run_checked("${build}/pair-run" --weak-products "${root}/models" 500 0.3)
            run_checked("${build}/pair-run" --weak-vertices "${root}/models" 500 0.3)
            run_checked("${build}/pair-run" --boson-vertices "${root}/models" 500 0.3)

            # A spectator mass changes the loop even though the two
            # external spinor lines and all their couplings still agree.
            set(other "${src}/different-model")
            file(MAKE_DIRECTORY "${other}")
            foreach(file IN ITEMS prtcls1.mdl func1.mdl amps1.mdl extlib1.mdl)
                configure_file("${root}/models/${file}" "${other}/${file}" COPYONLY)
            endforeach()
            file(READ "${root}/models/vars1.mdl" variables)
            string(REGEX REPLACE "Mm +[|][^|]+[|]" "Mm      |0.11         |" changed "${variables}")
            file(WRITE "${other}/vars1.mdl" "${changed}")
            foreach(option IN ITEMS --ew --ew-rate --with-closed --weak --weak-boxes --weak-products --weak-vertices --boson-vertices)
                execute_process(COMMAND "${build}/pair-run" "${option}" "${other}"
                    RESULT_VARIABLE status ERROR_VARIABLE why)
                if(status STREQUAL "0" OR NOT why MATCHES "Model inputs differ")
                    message(FATAL_ERROR "${option} did not reject a changed spectator mass. ${why}")
                endif()
            endforeach()
        else()
            run_checked("${build}/pair-run" 500 0.3)
        endif()
    endif()
    if(mode STREQUAL "photonic")
        run_checked("${build}/verify" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}" "${bottom}")
        run_checked("${CMAKE_COMMAND}" --build "${build}" --target verify_bottom)
        run_checked("${build}/verify_bottom" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
    else()
        run_checked("${build}/verify" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
    endif()
endforeach()

# Preserve failed runs for diagnosis, discard successful generated projects.
file(REMOVE_RECURSE "${work}")
