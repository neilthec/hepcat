// Validation-only provider. This library uses the same observables, recoil
// and subtraction as the HEPCAT integration, but links no HEPCAT amplitudes.
// Each worker loads a single independent MadGraph / MadLoop channel.
#include "qed_nlo_matrix.hpp"
#include <cmath>
#include <random>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <filesystem>
#include <stdexcept>

namespace hepcat::qed_nlo {
namespace {
using evaluator = int (*)(const double*, double*);
struct source {
    std::string stem;
    evaluator tree, radiation, loop;
    int (*hel)(const double*,int,double*);
    explicit source(const char* path){
        if(!path)throw std::runtime_error("Specify the MG channel library with HEPCAT_NLO_MG");
        stem=std::filesystem::path(path).stem().string();
        auto* handle=dlopen(path,RTLD_LOCAL|RTLD_NOW);
        if(!handle)throw std::runtime_error(dlerror());
        auto init=reinterpret_cast<int(*)()>(dlsym(handle,"mg_init"));
        tree=reinterpret_cast<evaluator>(dlsym(handle,"mg_born"));
        radiation=reinterpret_cast<evaluator>(dlsym(handle,"mg_real"));
        loop=reinterpret_cast<evaluator>(dlsym(handle,"mg_virtual"));
        hel=reinterpret_cast<decltype(hel)>(dlsym(handle,"mg_hel"));
        if(!init||!tree||!radiation||!loop||init()!=0)
            throw std::runtime_error("MadGraph initialization failed");
    }
    void run(evaluator f,std::string legs,const event& p,double* result)const {
        for(auto& leg:legs)leg=leg=='E'?'p':leg=='e'?'m':leg;
        if(legs!=stem)throw std::runtime_error("MadGraph label mismatch "+legs+" vs "+stem);
        int rc=f(p[0].data(),result);
        if(rc)throw std::runtime_error("MadGraph returned "+std::to_string(rc));
    }
};
const source& mg(){
    static source s(std::getenv("HEPCAT_NLO_MG"));
    return s;
}
}
weight repeat_madloop(const std::string& l,const event& p) {
    static source higher(std::getenv("HEPCAT_NLO_MG_RESCUE"));
    double w[4]{};
    higher.run(higher.loop,l,p,w);
    if(std::abs(w[3])>1e-7*std::max(w[0],std::abs(w[1])))
        throw std::runtime_error("Nonzero quadruple-precision double pole");
    std::fprintf(stderr,"Replayed MadLoop virtual point in quadruple precision\n");
    return {w[0],w[1],w[2]};
}
matrix::matrix(const std::string&,double alpha):e2_(0){
    if(std::abs(alpha*137.035999084-1)>1e-13)
        throw std::runtime_error("MadGraph reference requires its fixed on-shell coupling");
    mg();
}
double matrix::born(const std::string& l,const event& p)const {
    double b;
    mg().run(mg().tree,l,p,&b);
    return b;
}
double matrix::real(const std::string& l,const event& p)const {
    double r;
    if(l.back()!='a')throw std::runtime_error("Expected real photon last");
    mg().run(mg().radiation,l.substr(0,l.size()-1),p,&r);
    return r;
}
weight matrix::evaluate(const std::string& l,const event& p)const {
    double w[4]{};
    const char* seed=std::getenv("HEPCAT_NLO_MG_SPINS");
    if(l=="aaaaaa" && seed){
        static std::mt19937 rng(std::stoul(seed));
        if(mg().stem!=l || !mg().hel || mg().hel(p[0].data(),int(rng()&63),w))
            throw std::runtime_error("Failed six-photon MadLoop sample");
    }else{
        mg().run(mg().loop,l,p,w);
    }
    if(std::abs(w[3])>1e-7*std::max(w[0],std::abs(w[1])))
        throw std::runtime_error("Nonzero MadLoop double pole");
    return {w[0],w[1],w[2]};
}
}
