# Build and run an exported W-pair project against the linked integral library.
cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(src "${HEPCAT_BUILD}/ww-spinas-${run}")
set(build "${src}/build")
function(run_checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "W-pair SPINAS command failed (${result}): ${ARGV}")
    endif()
endfunction()

run_checked("${EXPORTER}" "${root}/models" ww --spinas "${src}")
file(APPEND "${src}/CMakeLists.txt"
    "\nadd_executable(verify \"${CMAKE_CURRENT_LIST_DIR}/sm-ww-spinas.cpp\")\n"
    "target_link_libraries(verify PRIVATE ww-core)\n"
    "add_executable(current \"${CMAKE_CURRENT_LIST_DIR}/sm-ww-current.cpp\")\n"
    "target_compile_definitions(current PRIVATE CHECK_WW_SPINAS)\n"
    "target_link_libraries(current PRIVATE ww-core)\n"
    "add_executable(neutral \"${CMAKE_CURRENT_LIST_DIR}/sm-ww-neutral.cpp\")\n"
    "target_compile_definitions(neutral PRIVATE CHECK_WW_SPINAS)\n"
    "target_link_libraries(neutral PRIVATE ww-core)\n"
    "add_executable(outgoing \"${CMAKE_CURRENT_LIST_DIR}/sm-ww-outgoing.cpp\")\n"
    "target_compile_definitions(outgoing PRIVATE CHECK_WW_SPINAS)\n"
    "target_link_libraries(outgoing PRIVATE ww-core)\n"
    "add_executable(virtual_check \"${CMAKE_CURRENT_LIST_DIR}/sm-ww-virtual.cpp\")\n"
    "target_compile_definitions(virtual_check PRIVATE CHECK_WW_SPINAS)\n"
    "target_link_libraries(virtual_check PRIVATE ww-core)\n")
run_checked("${CMAKE_COMMAND}" -S "${src}" -B "${build}" -DCMAKE_BUILD_TYPE=Release
    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
run_checked("${CMAKE_COMMAND}" --build "${build}" --parallel 2)
run_checked("${build}/ww-run" "${root}/models" 500 0.3)
run_checked("${build}/ww-run" --rate "${root}/models" 500 32)
run_checked("${build}/ww-run" --current "${root}/models" 500 0.3)
run_checked("${build}/current" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
run_checked("${build}/ww-run" --neutral "${root}/models" 500 0.3)
run_checked("${build}/neutral" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
run_checked("${build}/ww-run" --outgoing "${root}/models" 500 0.3)
run_checked("${build}/outgoing" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
run_checked("${build}/ww-run" --full "${root}/models" 500 0.3)
run_checked("${build}/virtual_check" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")
run_checked("${build}/verify" "${root}/models" "${CMAKE_CURRENT_LIST_DIR}")

# A changed mass in an internal loop requires a new export.
set(other "${src}/different-model")
file(MAKE_DIRECTORY "${other}")
foreach(file IN ITEMS prtcls1.mdl func1.mdl amps1.mdl extlib1.mdl)
    configure_file("${root}/models/${file}" "${other}/${file}" COPYONLY)
endforeach()
file(READ "${root}/models/vars1.mdl" original)
string(REGEX REPLACE "Mm +[|][^|]+[|]" "Mm      |0.11         |" changed "${original}")
file(WRITE "${other}/vars1.mdl" "${changed}")
execute_process(COMMAND "${build}/ww-run" "${other}" RESULT_VARIABLE status ERROR_VARIABLE why)
if(status STREQUAL "0" OR NOT why MATCHES "Model inputs differ")
    message(FATAL_ERROR "The generated project did not reject the changed spectator mass. ${why}")
endif()

# Keep failed builds for diagnosis.
file(REMOVE_RECURSE "${src}")
