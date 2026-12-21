#pragma once
#include "amp_expression.hpp"
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace hepcat::sm_loop::linked {
inline std::ofstream file(const std::filesystem::path& path) {
    std::ofstream f;
    f.exceptions(std::ios::badbit|std::ios::failbit);
    f.open(path);
    return f;
}

inline void formula(const std::filesystem::path& dir,const std::string& key,const amp_expression& x) {
    if (key.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.")!=key.npos)
        throw std::invalid_argument("Invalid field in the loop file name");
    file(dir/(key+".wl"))<<x.mathematica_compact()<<'\n';
    file(dir/(key+".tex"))<<x.latex_compact()<<'\n';
}

inline constexpr auto build=R"cmake(project(hepcat_${client} LANGUAGES CXX)
if(NOT EXISTS "${SPINAS_ROOT}/include/spinas.h" OR NOT EXISTS "${HEPCAT_BUILD}/CMakeCache.txt")
    message(FATAL_ERROR "Set SPINAS_ROOT and HEPCAT_BUILD")
endif()
load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_
    CMAKE_HOME_DIRECTORY GMP_INCLUDE_DIR GMPXX_LIBRARY GMP_LIBRARY)
find_package(Threads REQUIRED)
file(GLOB sources CONFIGURE_DEPENDS "${SPINAS_ROOT}/source/*.cpp")
add_library(${client}-core STATIC ${sources})
target_include_directories(${client}-core PUBLIC "${SPINAS_ROOT}/include" "${hc_CMAKE_HOME_DIRECTORY}"
    "${CMAKE_CURRENT_SOURCE_DIR}")
target_include_directories(${client}-core SYSTEM PUBLIC "${hc_GMP_INCLUDE_DIR}")
target_compile_definitions(${client}-core PUBLIC WITH_LONG_DOUBLE)
target_compile_features(${client}-core PUBLIC cxx_std_17)
foreach(name sm_loop loop_sewing reduce)
    find_library(lib_${name} NAMES hepcat_${name} HINTS "${HEPCAT_BUILD}" NO_DEFAULT_PATH REQUIRED)
    target_link_libraries(${client}-core PUBLIC "${lib_${name}}")
endforeach()
target_link_libraries(${client}-core PUBLIC "${hc_GMPXX_LIBRARY}" "${hc_GMP_LIBRARY}" Threads::Threads)
add_executable(${client}-run run.cpp)
target_link_libraries(${client}-run PRIVATE ${client}-core)
)cmake";

inline void project(const std::filesystem::path& output,const std::string& name,
                    const char* header,const char* program) {
    if (name.empty() || name.find_first_not_of("abcdefghijklmnopqrstuvwxyz_")!=name.npos)
        throw std::invalid_argument("Invalid SPINAS project name");
    file(output/(name+".hpp"))<<header;
    file(output/"CMakeLists.txt")<<"cmake_minimum_required(VERSION 3.18)\nset(client "<<name<<")\n"<<build;
    file(output/"run.cpp")<<program;
}
} // namespace hepcat::sm_loop::linked
