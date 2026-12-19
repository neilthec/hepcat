#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
extern "C" int hepcat_nlo_init(const char*,const char*,double,double,double,double,double);
extern "C" const char* hepcat_nlo_error();
extern "C" double hepcat_nlo_weight(int,const double*);

namespace {
constexpr int host_legs=HOST_LEGS;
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
    if(mode<0 || mode>5 || mode==3 || legs.size()+(mode==2)!=host_legs)fail("Incorrect phase-space multiplicity");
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
    if(!std::isfinite(*w)){
        std::fprintf(stderr,"HEPCAT failed at evaluation %llu, momenta in beam order\n",calls.n);
        for(int i=0;i<host_legs;++i)
            std::fprintf(stderr,"%.17g %.17g %.17g %.17g\n",p[4*i],p[4*i+1],p[4*i+2],p[4*i+3]);
        fail(hepcat_nlo_error());
    }
}
