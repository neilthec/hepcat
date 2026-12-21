# Export one runtime-selectable project. Test every generated quark and
# lepton choice against the independent complex matrix elements.
cmake_minimum_required(VERSION 3.18)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
string(RANDOM LENGTH 12 run)
set(src "${HEPCAT_BUILD}/pair-gluon-spinas-${run}")
function(checked)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
    if(NOT result STREQUAL "0")
        message(FATAL_ERROR "Pair gluon SPINAS failure (${result}) in ${ARGV}")
    endif()
endfunction()

checked("${EXPORTER}" "${root}/models" pair-gluon --spinas "${src}")
file(GLOB wl "${src}/formulas/*.wl")
list(LENGTH wl count)
if(NOT count EQUAL 720)
    message(FATAL_ERROR "Missing pair formulas, expected 360 Born and 360 virtual")
endif()
foreach(path IN LISTS wl)
    string(REGEX REPLACE "\\.wl$" ".tex" tex "${path}")
    file(SIZE "${tex}" bytes)
    if(bytes LESS 1)
        message(FATAL_ERROR "Empty pair formula ${tex}")
    endif()
endforeach()
file(APPEND "${src}/CMakeLists.txt"
    "\nadd_executable(compare \"${CMAKE_CURRENT_LIST_DIR}/sm-pair-gluon.cpp\")\n"
    "target_compile_definitions(compare PRIVATE CHECK_SPINAS_PAIR_GLUON)\n"
    "target_link_libraries(compare PRIVATE pair_gluon-core)\n")
checked("${CMAKE_COMMAND}" -S "${src}" -B "${src}/build" -DCMAKE_BUILD_TYPE=Release
    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DHEPCAT_BUILD=${HEPCAT_BUILD}")
checked("${CMAKE_COMMAND}" --build "${src}/build" --parallel 2)
checked("${src}/build/pair_gluon-run" "${root}/models")
set(compare "${src}/build/compare")
set(feynman "${CMAKE_CURRENT_LIST_DIR}/pair-gluon-reference")
set(madloop "${CMAKE_CURRENT_LIST_DIR}/pair-gluon-madloop")
checked("${compare}" "${root}/models" --reference "${feynman}/reference.csv")
checked("${compare}" "${root}/models" --reference-neutrino "${feynman}/neutrino.csv")
checked("${compare}" "${root}/models" --madloop "${madloop}")
checked("${compare}" "${root}/models" --madloop-neutrino "${madloop}")
# Keep failed exports for diagnosis. Remove only this successful test run.
file(REMOVE_RECURSE "${src}")
