#include "sm_two_point_spinas.hpp"
#include "sm_boson_formula.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_mixed_two.hpp"

#include <fstream>
#include <functional>
#include <optional>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using visitor=std::function<void(const std::string&,const amp_expression&)>;
struct channel { const char *name,*a,*b; };
constexpr channel ew[]={{"AA","A.+","A.-"},{"AZ","A.+","Z"},{"ZZ","Z","Z"},
                        {"WW","W+","W-"},{"hh","h","h"}};
constexpr channel mixed[]={{"Ah","A","h"},{"Zh","Z","h"},{"AG","A","G"},
                           {"ZG","Z","G"},{"hG","h","G"}};

// Visit one family at a time. Hold only the current symbolic arena.
void visit(const model& sm,const std::string& filter,const visitor& emit) {
    const auto selected=[&](const std::string& key){return filter.empty() || filter==key;};
    for (const auto& f:sm.particles()) if (f.spin2==1 && selected(f.name)) {
        const auto a=sew_fermion(sm,f.name);
        emit(f.name+".L",a.left);
        emit(f.name+".R",a.right);
        emit(f.name+".S",a.scalar);
    }
    for (const auto& t:ew) if (selected(t.name)) {
        const boson_formula a(sm,{t.a,t.b});
        if (!a.products()) throw std::invalid_argument("Missing two-point interactions");
        emit(std::string(t.name)+".uv",a.uv());
        emit(std::string(t.name)+".finite",a.finite());
    }
    for (const auto& t:mixed) if (selected(t.name)) {
        const auto a=sew_mixed_two(sm,t.a,t.b);
        emit(std::string(t.name)+".uv",a.uv);
        emit(std::string(t.name)+".finite",a.finite);
    }
    if (selected("GG")) {
        const auto a=sew_gluon_two(sm);
        emit("GG.gauge",a.gauge);
        emit("GG.quarks",a.quarks);
        emit("GG.total",a.total);
    }
}

std::ofstream file(const std::filesystem::path& path) {
    std::ofstream f;
    f.exceptions(std::ios::badbit|std::ios::failbit);
    f.open(path);
    return f;
}

constexpr auto header=R"cpp(#pragma once
#include "model.hpp"
#include "sm_fermion_loop.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_mixed_two.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace two_project {
using namespace hepcat::sm_loop;
using complex=ct_value::number;
using real=long double;
using particle=spinas::particle;
enum class crossing { sum, difference };

// Only the two physical ends are SPINAS particles.
struct transfer {
    real s;
    spinas::cmatrix lower,upper;
    transfer(particle& p,particle& q,crossing how):
        s(p.mass()*p.mass()+q.mass()*q.mass()+(how==crossing::sum?2:-2)*p.dot(q)),
        lower(how==crossing::sum?p.lmat()+q.lmat():p.lmat()-q.lmat()),
        upper(how==crossing::sum?p.umat()+q.umat():p.umat()-q.umat()) {
        if (!std::isfinite(s)) throw std::invalid_argument("Nonfinite transfer");
    }
};

// Momentum and mass products before the signs of the inverse are applied.
struct open_line {
    ct_value angle_square,square_angle,angle_angle,square_square;
};

class insertions {
    const hepcat::model& sm;
    electroweak ew;
    fermion_loop matter;
public:
    explicit insertions(const hepcat::model& m):
        sm(m),ew(m,model_ew_inputs(m)),matter(m,ew.inputs(),model_alpha_s(m)) {}
    insertions(hepcat::model&&)=delete;
    fermion_self_energy fermion(const std::string& name,const transfer& k) const {
        return matter.self_energy(name,k.s);
    }
    open_line contract(const std::string& name,const transfer& k,
                       const spinas::cvector& angle,const spinas::cvector& square,
                       const spinas::cvector& ket_angle,const spinas::cvector& ket_square) const {
        const auto f=fermion(name,k);
        const auto S=ct_value::variation(f.scalar.value);
        return {ct_value(angle*k.lower*ket_square)*ct_value::variation(f.left.value),
                ct_value(square*k.upper*ket_angle)*ct_value::variation(f.right.value),
                ct_value(angle*ket_angle)*S,ct_value(square*ket_square)*S};
    }
    ew_projection boson(ew_channel channel,const transfer& k) const {
        const auto p=ew.self_energy(channel,k.s);
        return {p.transverse.value,p.parallel.value};
    }
    ct_value mixed(const std::string& a,const std::string& b) const {
        const auto f=sew_mixed_two(sm,a,b);
        if (f.uv.str()!="0" || f.finite.str()!="0")
            throw std::logic_error("Mixed two-point product did not cancel");
        return {};
    }
    gluon_two_result gluon(const transfer& k) const { return gluon_two(sm,k.s); }
    // Apply only to the Born term carrying this exchange.
    ct_value exchange(const transfer& k,complex born) const {
        return ct_value(-born)*gluon(k).total;
    }
};
} // namespace two_project
)cpp";

constexpr auto build=R"cmake(cmake_minimum_required(VERSION 3.18)
project(hepcat_two LANGUAGES CXX)
if(NOT EXISTS "${SPINAS_ROOT}/include/spinas.h" OR NOT EXISTS "${HEPCAT_BUILD}/CMakeCache.txt")
    message(FATAL_ERROR "Set SPINAS_ROOT and HEPCAT_BUILD")
endif()
load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_
    CMAKE_HOME_DIRECTORY GMP_INCLUDE_DIR GMPXX_LIBRARY GMP_LIBRARY)
find_package(Threads REQUIRED)
file(GLOB sources CONFIGURE_DEPENDS "${SPINAS_ROOT}/source/*.cpp")
add_library(two-core STATIC ${sources})
target_include_directories(two-core PUBLIC "${SPINAS_ROOT}/include" "${hc_CMAKE_HOME_DIRECTORY}"
    "${CMAKE_CURRENT_SOURCE_DIR}")
target_include_directories(two-core SYSTEM PUBLIC "${hc_GMP_INCLUDE_DIR}")
target_compile_definitions(two-core PUBLIC WITH_LONG_DOUBLE)
target_compile_features(two-core PUBLIC cxx_std_17)
foreach(name sm_loop loop_sewing reduce)
    find_library(lib_${name} NAMES hepcat_${name} HINTS "${HEPCAT_BUILD}" NO_DEFAULT_PATH REQUIRED)
    target_link_libraries(two-core PUBLIC "${lib_${name}}")
endforeach()
target_link_libraries(two-core PUBLIC "${hc_GMPXX_LIBRARY}" "${hc_GMP_LIBRARY}" Threads::Threads)
add_executable(two-run run.cpp)
target_link_libraries(two-run PRIVATE two-core)
)cmake";

constexpr auto driver=R"cpp(#include "two.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    using namespace two_project;
    if (argc!=2) throw std::invalid_argument("Supply the models directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    const insertions loop(sm);
    const real a[]={20,0,0,20},b[]={20,0,0,-20};
    particle p(a,0),q(b,0);
    const transfer k(p,q,crossing::difference);
    std::cout<<std::setprecision(14)<<"Model 1, s = "<<k.s<<" GeV^2\n"
             <<"Finite coefficients before subtraction\n";
    for (const auto& f:sm.particles()) if (f.spin2==1) {
        const auto v=loop.fermion(f.name,k);
        std::cout<<f.name<<"  L "<<v.left.value.finite<<"  R "<<v.right.value.finite
                 <<"  S "<<v.scalar.value.finite<<'\n';
    }
    for (auto [name,c]:{std::pair{"AA",ew_channel::aa},{"AZ",ew_channel::az},{"ZZ",ew_channel::zz},
                         {"WW",ew_channel::ww},{"hh",ew_channel::hh}})
        std::cout<<name<<"  "<<loop.boson(c,k).transverse.finite<<'\n';
    for (auto [x,y]:{std::pair{"A","h"},{"Z","h"},{"A","G"},{"Z","G"},{"h","G"}})
        std::cout<<x<<y<<"  "<<loop.mixed(x,y).finite<<'\n';
    const auto g=loop.gluon(k);
    std::cout<<"GG  adjoint "<<g.gauge.finite<<"  quarks "<<g.quarks.finite
             <<"  total "<<g.total.finite<<'\n';
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
)cpp";
} // namespace

amp_expression two_point_formula(const model& sm,const std::string& label) {
    const auto i=label.find('.');
    if (!i || i==std::string::npos) throw std::invalid_argument("Use field.coefficient");
    std::optional<amp_expression> result;
    visit(sm,label.substr(0,i),[&](const auto& key,const auto& value){
        if (key==label) result=value;
    });
    if (!result) throw std::invalid_argument("Unknown two-point coefficient "+label);
    return *result;
}

void write_two_point_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    visit(sm,"",[&](const std::string& key,const amp_expression& x) {
        if (key.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.")!=key.npos)
            throw std::invalid_argument("Invalid field in the two-point file name");
        file(dir/(key+".wl"))<<x.mathematica_compact()<<'\n';
        file(dir/(key+".tex"))<<x.latex_compact()<<'\n';
    });
    file(output/"two.hpp")<<header;
    file(output/"CMakeLists.txt")<<build;
    file(output/"run.cpp")<<driver;
}
} // namespace hepcat::sm_loop
