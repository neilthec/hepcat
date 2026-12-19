#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
extern "C" int hepcat_nlo_init(const char*,const char*,double,double,double,double,double);
extern "C" const char* hepcat_nlo_error();
extern "C" double hepcat_nlo_weight(int,const double*);

namespace {
[[noreturn]] void fail(const char* reason){
    std::fprintf(stderr,"HEPCAT MadEvent: %s\n",reason);
    std::exit(2);
}
int initialize(){
    std::ifstream f("../hepcat.in");
    std::string path,legs;
    int mode;
    double m,E,inv,c,d;
    if(!std::getline(f,path)||!(f>>legs>>mode>>m>>E>>inv>>c>>d))fail("Missing hepcat.in");
    if(mode<0 || mode>5 || mode==3 || legs.size()+(mode==2)!=HOST_LEGS)fail("Incorrect phase-space multiplicity");
    if(hepcat_nlo_init(path.c_str(),legs.c_str(),m,E,inv,c,d))fail(hepcat_nlo_error());
    std::fprintf(stderr,"HEPCAT provider %s mode %d\n",legs.c_str(),mode);
    return mode;
}
}
extern "C" void hc_weight_(const double* p,double* w){
    static const int mode=initialize();
    struct counter {
        unsigned long long n = 0;
        ~counter() { std::fprintf(stderr,"HEPCAT evaluations: %llu\n",n); }
    };
    static counter calls;
    ++calls.n;
    *w=hepcat_nlo_weight(mode,p);
    if(!std::isfinite(*w))fail(hepcat_nlo_error());
}
