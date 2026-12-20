// Run from the HEPCAT root. No beam energy, model parameters or event file.
// cmake -S csource -B tests/results/formulas -DCMAKE_BUILD_TYPE=Release
// cmake --build tests/results/formulas --target hepcat-loop-formulas -j2
// f=tests/results/formulas/hepcat-loop-formulas
// "$f" models qed F2 latex
// "$f" models qed eEA mathematica > tests/results/vertex.wl
// "$f" models qed AAAA cpp > tests/results/qed4.hpp
// "$f" models sm t.mass latex
// "$f" models sm hhh.t latex
// "$f" models sm hhhh.ct mathematica > tests/results/counterterm.wl
// "$f" models sm hhhh cpp > tests/results/higgs4.hpp

#include "qed_loop_formula.hpp"
#include "qed_loop_symbolic.hpp"
#include "sm_boson_formula.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_higgs_formula.hpp"
#include <iostream>
#include <stdexcept>

using hepcat::amp_expression;
using hepcat::model;

namespace {
void print(const amp_expression& a,const std::string& fmt) {
    if(fmt=="latex") std::cout<<a.latex()<<'\n';
    else if(fmt=="mathematica") std::cout<<a.mathematica()<<'\n';
    else if(fmt=="plain") std::cout<<a.plain_text()<<'\n';
    else throw std::invalid_argument("Use plain, latex or mathematica for this coefficient");
}

void qed(const std::string& path,const std::string& what,const std::string& fmt) {
    using namespace hepcat::qed_loop;
    model cubic(path,3,"QED",3);
    if(what=="F1" || what=="F2") {
        const auto f=sew_form_factors(cubic);
        return print(what=="F2"?f.F2:f.F1_minus_one,fmt);
    }
    if(what=="A" || what=="B" || what=="Pi" || what=="delta2" || what=="delta3") {
        const auto f=sew_two_point(cubic);
        if(what=="delta2") return print(f.delta2,fmt);
        if(what=="delta3") return print(f.delta3,fmt);
        return print(what=="Pi"?f.on_shell.Pi:what=="A"?f.on_shell.A:f.on_shell.B,fmt);
    }
    std::vector<leg> types;
    for(char x:what) {
        if(x=='e') types.push_back(leg::electron);
        else if(x=='E') types.push_back(leg::positron);
        else if(x=='A') types.push_back(leg::photon);
        else throw std::invalid_argument("Use e, E and A for the all-incoming QED ends");
    }
    const loop_formula f(types);
    if(fmt=="cpp") f.write_cpp(std::cout);
    else if(fmt=="latex") std::cout<<f.latex();
    else if(fmt=="mathematica") std::cout<<f.mathematica();
    else throw std::invalid_argument("Use latex, mathematica or cpp for a QED process");
}

void sm(const std::string& path,const std::string& what,const std::string& fmt) {
    using namespace hepcat::sm_loop;
    const model table(path,1,"SM",4);
    const auto end=what.find('.');
    const auto field=what.substr(0,end);
    const auto part=end==std::string::npos?"":what.substr(end+1);
    if(field=="hhh" || field=="hhhh") {
        const higgs_formula f(table,unsigned(field.size()));
        if(fmt=="cpp" && part.empty()) return f.write_cpp(std::cout);
        if(part=="ct") return print(f.counterterm(),fmt);
        if(part=="tree") return print(f.tree(),fmt);
        if(part=="bare") return print(f.bare(),fmt);
        if(part.empty()) throw std::invalid_argument("Specify .tree, .bare, .ct or a circulating particle");
        return print(f.contribution(part),fmt);
    }
    if(field=="hAA") {
        const boson_formula f(table,{"h","A.+","A.+"},ew_sector::full,part);
        return print(f.finite(),fmt);
    }
    const auto f=sew_fermion(table,field);
    if(part=="mass") return print(f.mass_ct,fmt);
    if(part=="L") return print(f.left,fmt);
    if(part=="R") return print(f.right,fmt);
    if(part=="S") return print(f.scalar,fmt);
    if(part=="ZL") return print(f.left_ct,fmt);
    if(part=="ZR") return print(f.right_ct,fmt);
    throw std::invalid_argument("Specify .L, .R, .S, .mass, .ZL or .ZR for the fermion");
}
}

int main(int argc,char** argv) try {
    if(argc!=5) throw std::invalid_argument("Usage: hepcat-loop-formulas models qed|sm expression format");
    const std::string theory=argv[2];
    if(theory=="qed") qed(argv[1],argv[3],argv[4]);
    else if(theory=="sm") sm(argv[1],argv[3],argv[4]);
    else throw std::invalid_argument("Choose qed or sm");
    if(!std::cout) throw std::runtime_error("Output failed");
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
