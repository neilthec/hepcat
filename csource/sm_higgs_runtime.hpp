#pragma once
#include "sm_higgs_formula.hpp"
#include <array>
#include <map>

namespace hepcat::sm_loop::higgs_runtime {
// A regular coefficient a + epsilon b multiplying at most one integral.
// Retain b times the UV pole before taking the four-dimensional limit.
struct number {
    using C=std::complex<long double>;
    C a{},b{},uv{},ir{},finite{};
    number() = default;
    number(long double c) : a(c) {}
    static number shift(const ew_term&);
    friend number operator+(number,number);
    friend number operator*(number,number);
};
number power(number,int);

class context {
  public:
    context(const model&,unsigned multiplicity,ew_inputs,higgs_kinematics,ew_sector,
            scalar_master,unsigned,long double);
    number parameter(const std::string&) const;
    number master(const std::string&,const std::vector<number>&) const;
    boson_loops::higgs_result finish(number,number,number,std::size_t) const;
  private:
    std::map<std::string,number> values;
    mutable std::map<std::array<long double,4>,std::array<number::C,2>> triangles;
    scalar_master provide;
    loop_sewing::integral::settings settings;
};
} // namespace hepcat::sm_loop::higgs_runtime
