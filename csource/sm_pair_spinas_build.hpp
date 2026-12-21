#pragma once
namespace hepcat::sm_loop::pair_build {
inline constexpr auto build=R"cmake(cmake_minimum_required(VERSION 3.18)
project(pair_spinas LANGUAGES CXX)
set(SPINAS_ROOT "" CACHE PATH "SPINAS source directory")
set(HEPCAT_ROOT "" CACHE PATH "HEPCAT source directory")
set(HEPCAT_BUILD "" CACHE PATH "Optional HEPCAT build directory")
if(NOT EXISTS "${SPINAS_ROOT}/include/spinas.h")
    message(FATAL_ERROR "Set SPINAS_ROOT to the SPINAS source directory")
endif()
if(HEPCAT_BUILD)
    load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_ CMAKE_HOME_DIRECTORY)
    get_filename_component(HEPCAT_ROOT "${hc_CMAKE_HOME_DIRECTORY}/.." ABSOLUTE)
endif()
if(NOT EXISTS "${HEPCAT_ROOT}/csource/sm_pair_spinas_kernel.hpp")
    message(FATAL_ERROR "Set HEPCAT_ROOT or HEPCAT_BUILD to the matching checkout or build")
endif()

# Compile only the SPINAS core. Keep the spinor and integral precision consistent.
file(GLOB spinas_sources CONFIGURE_DEPENDS "${SPINAS_ROOT}/source/*.cpp")
add_library(pair-core STATIC ${spinas_sources})
target_include_directories(pair-core PUBLIC "${SPINAS_ROOT}/include"
    "${HEPCAT_ROOT}/csource" "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_definitions(pair-core PUBLIC WITH_LONG_DOUBLE)
target_compile_features(pair-core PUBLIC cxx_std_17)
add_executable(pair-run run.cpp)
target_link_libraries(pair-run PRIVATE pair-core)
)cmake";

inline constexpr auto link_nlo=R"cmake(if(HEPCAT_BUILD)
    load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_
        CMAKE_Fortran_COMPILER HEPCAT_SM_PAIR GMP_INCLUDE_DIR GMPXX_LIBRARY GMP_LIBRARY COLLIER_LIBRARY)
    if(NOT hc_HEPCAT_SM_PAIR)
        message(FATAL_ERROR "Build HEPCAT with HEPCAT_SM_PAIR=ON first")
    endif()
    set(CMAKE_Fortran_COMPILER "${hc_CMAKE_Fortran_COMPILER}")
    enable_language(Fortran)
    find_package(Threads REQUIRED)
    target_compile_definitions(pair-core PUBLIC ${pair_loop_definition})
    target_include_directories(pair-core SYSTEM PUBLIC "${hc_GMP_INCLUDE_DIR}")
    foreach(name sm_pair sm_loop loop_sewing reduce)
        find_library(lib_${name} NAMES hepcat_${name} HINTS "${HEPCAT_BUILD}" NO_DEFAULT_PATH REQUIRED)
        add_library(${name} UNKNOWN IMPORTED)
        set_target_properties(${name} PROPERTIES IMPORTED_LOCATION "${lib_${name}}")
        target_link_libraries(pair-core PUBLIC ${name})
    endforeach()
    add_library(collier UNKNOWN IMPORTED)
    set_target_properties(collier PROPERTIES IMPORTED_LOCATION "${hc_COLLIER_LIBRARY}")
    target_link_libraries(pair-core PUBLIC collier "${hc_GMPXX_LIBRARY}" "${hc_GMP_LIBRARY}"
        Threads::Threads ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
    target_link_directories(pair-core PUBLIC ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
endif()
)cmake";

} // namespace hepcat::sm_loop::pair_build
