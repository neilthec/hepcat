// Evaluate a native CalcHEP squared matrix element on common accepted events.
// Input: physical e-,e+ beams, alternating e-,e+ pairs, then photons (GeV).
// Compile with c++ -std=c++17 -I$CALCHEP/include shared_ch.cpp -o shared_ch -ldl.
#include "num_out.h"
#include <algorithm>
#include <cmath>
#include <dlfcn.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char** argv) try {
    if (argc != 6) throw std::invalid_argument("shared_ch N K INPUT OUTPUT NATIVE_LIBRARY");
    const int n = std::stoi(argv[1]), k = std::stoi(argv[2]);
    if (n<4 || n>9 || k<1 || 2*k>n) throw std::invalid_argument("Invalid QED process");
    auto lib = dlopen(argv[5], RTLD_LOCAL | RTLD_NOW);
    if (!lib) throw std::runtime_error(dlerror());
    auto m = static_cast<CalcHEP_interface*>(dlsym(lib, "interface_ext"));
    if (!m) m = static_cast<CalcHEP_interface*>(dlsym(lib, "interface_hepcat_validation_u"));
    if (!m || m->nin!=2 || m->nout!=n-2 || m->nprc!=1 || m->nvar!=2)
        throw std::runtime_error("Wrong native CalcHEP process");
    for (int i=1; i<=m->nvar; ++i) {
        std::string var = m->varName[i];
        if (var=="EE") m->va[i]=.31333L;
        else if (var=="Me") m->va[i]=.0005L;
        else throw std::runtime_error("Unexpected QED model parameter "+var);
    }
    if (m->calcFunc()) throw std::runtime_error("CalcHEP model setup failed");
    std::vector<int> order(n), pdgs(n,22);
    for (int i=0; i<2*k; ++i) pdgs[i] = i%2 ? -11 : 11;
    for (int i=0; i<n; ++i) {
        int pdg=0;
        m->pinf(1,i+1,nullptr,&pdg);
        auto it=std::find(pdgs.begin(),pdgs.end(),pdg);
        if (!pdg || it==pdgs.end() || (i<2 && it!=pdgs.begin()+i))
            throw std::runtime_error("Wrong native particle list");
        order[i]=int(it-pdgs.begin());
        *it=0;
    }
    std::ifstream in(argv[3],std::ios::binary);
    std::ofstream out(argv[4],std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    std::vector<double> data(4*n);
    std::vector<REAL> point(4*n);
    std::size_t count=0;
    while (in.read(reinterpret_cast<char*>(data.data()),data.size()*sizeof(double))) {
        for (int i=0; i<n; ++i)
            std::copy_n(data.begin()+4*order[i],4,point.begin()+4*i);
        int err=0;
        // CalcHEP's generated sqme already includes incoming spin averaging
        // and the outgoing identical-particle factorials.
        double value=m->sqme(1,0,point.data(),nullptr,&err);
        if (err || !(value>0 && std::isfinite(value))) {
            std::cerr<<"Native CalcHEP error "<<err<<", value "<<value
                     <<" at accepted point "<<count<<" in "<<argv[3]<<"\n";
            return 2;
        }
        out.write(reinterpret_cast<char*>(&value),sizeof(value));
        ++count;
    }
    if (!count || !in.eof() || in.gcount()) throw std::runtime_error("Bad momentum file");
    out.close();
    std::cout<<count<<" accepted points\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
