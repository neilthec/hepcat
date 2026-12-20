/*
   h h -> h h at one loop, from a symbolic HEPCAT result to a SPINAS process.
   Run from the HEPCAT root with GMP, COLLIER and the SPINAS sources available.
   COLLIER_ROOT points to a COLLIER build containing the library and modules.
   Add -DHEPCAT_COLLIER_QUAD=ON only if COLLIER uses binary128 internally.

   b="$PWD/tests/results/full-sm-loop"
   out="$PWD/tests/results/hhhh-spinas"
   sp="$HOME/code/spinas"

   # Skip the next four commands when the matching libraries are already built.
   cmake -S "$sp" -B "$sp/build" -DPRECISION_TYPE=LONG_DOUBLE
   cmake --build "$sp/build" --target spinas_static -j2
   cmake -S csource -B "$b" -DHEPCAT_QED_NLO=ON -DCOLLIER_ROOT="$COLLIER_ROOT" -DCMAKE_BUILD_TYPE=Release
   cmake --build "$b" --target hepcat_sm_loop hepcat_qed_nlo -j2

   # On Homebrew use export CPATH="$(brew --prefix)/include" and
   # export LIBRARY_PATH="$(brew --prefix)/lib" if GMP is outside the search path.
   mkdir -p "$out"
   c++ -std=c++17 -Icsource -DHEPCAT_EMIT_HIGGS4 tests/SM-hhhh-spinas.cpp \
       -L"$b" -lhepcat_sm_loop -lhepcat_loop_sewing -lhepcat_reduce -lgmpxx -lgmp -o "$out/emit"
   "$out/emit" models "$out/higgs4.hpp"
   c++ -std=c++17 -O2 -DWITH_LONG_DOUBLE -Icsource -I"$out" -I"$sp/include" \
       tests/SM-hhhh-spinas.cpp "$sp/build/libspinas.a" -L"$b" -Wl,-rpath,"$b" \
       -lhepcat_sm_loop -lhepcat_loop_sewing -lhepcat_qed_nlo -lhepcat_reduce -lgmpxx -lgmp -o "$out/hhhh"
   "$out/hhhh" models

   Optional signed MadLoop comparison after generation and compilation
   "$out/hhhh" models tests/checks/fermion-madloop/hhhh.csv
*/
#include "sm_higgs_formula.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>

#ifdef HEPCAT_EMIT_HIGGS4
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Usage: emit models output.hpp");
    const hepcat::model sm(argv[1],1,"SM",4);
    const hepcat::sm_loop::higgs_formula formula(sm,4);
    std::ofstream out(argv[2]);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    formula.write_cpp(out);
    out.close();
    std::cout<<"Generated "<<argv[2]<<" from the full symbolic SM expression.\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
#else
#include "sm_higgs_spinas.hpp"
#include <algorithm>
#include <iomanip>
#include <sstream>

namespace {
using namespace hepcat::sm_loop;
using complex=ct_value::number;

void check(complex value,complex expected,const char* name) {
    if (!(std::abs(value-expected)<=1e-10L*(1+std::abs(expected)))) {
        std::cerr<<name<<" gave "<<value<<", expected "<<expected<<'\n';
        throw std::runtime_error("Amplitude check failed");
    }
}

// The optional validation reads a complex amplitude, including both pole
// coefficients, from an independent calculation. No result enters generation.
long double compare(std::istream& file,ldouble energy,ldouble cosine,const higgs_spinas& p) {
    std::string line;
    std::getline(file,line);
    std::replace(line.begin(),line.end(),',',' ');
    std::istringstream row(line);
    long double e,c,tree,r,i,u,v,u2,v2;
    if (!(row>>e>>c>>tree>>r>>i>>u>>v>>u2>>v2))
        throw std::runtime_error("Missing or invalid MadLoop row");
    check(e,energy,"Reference energy");
    check(c,cosine,"Reference angle");
    check(p.amp(),tree,"MadLoop Born amplitude");
    check(p.loop(),{r,i},"MadLoop finite loop");
    check(p.result().uv+p.result().ir,{u,v},"MadLoop simple pole");
    check(0,{u2,v2},"MadLoop double pole");
    check(p.amp2(),tree*tree/2,"Symmetrized Born square");
    check(p.virtual_amp2(),tree*r,"Symmetrized interference");
    return std::abs(p.loop()-complex(r,i));
}
}

int main(int argc,char** argv) try {
    if (argc>3) throw std::invalid_argument("Usage: hhhh [models [hhhh.csv]]");
    const hepcat::model sm(argc>1?argv[1]:"models",1,"SM",4);
    ew_inputs in;
    in.mh=95;
    in.mw=80.419L;
    in.scale=in.mz=91.188L;
    in.alpha=1/132.507L;
    in.masses={173}; // Top only. All other fermion masses vanish.
    higgs_spinas process(sm,in);
    std::ifstream reference;
    if (argc==3) {
        reference.open(argv[2]);
        std::string header;
        if (!std::getline(reference,header)) throw std::runtime_error("Cannot read MadLoop file");
    }

    std::ostringstream table;
    table<<std::setprecision(12)
         <<"h h -> h h     Born B and finite loop L, with overall i removed\n"
         <<"sqrt(s) [GeV]  cos(theta)"<<std::setw(20)<<"B"<<std::setw(20)<<"Re L"
         <<std::setw(20)<<"Im L"<<std::setw(20)<<"|B|^2"<<std::setw(20)<<"2 Re(B* L)"<<'\n';
    long double worst_loop=0, worst_uv=0;
    struct point { ldouble energy, cosine; };
    const point sample[]={{210,0.3L},{250,-0.6L},{400,0.2L}};
    for (auto [energy,c]:sample) {
        const ldouble e=energy/2, p=std::sqrt(e*e-in.mh*in.mh);
        const ldouble x=p*std::sqrt(1-c*c), z=p*c;
        const ldouble p1[]={e,0,0,p}, p2[]={e,0,0,-p};
        const ldouble p3[]={e,x,0,z}, p4[]={e,-x,0,-z};
        process.set_momenta(p1,p2,p3,p4);
        const auto amp=process.result();
        table<<std::setw(13)<<energy<<std::setw(12)<<c
             <<std::setw(20)<<amp.tree.real()<<std::setw(20)<<amp.finite.real()
             <<std::setw(20)<<amp.finite.imag()<<std::setw(20)<<process.born_squared()
             <<std::setw(20)<<process.interference()<<'\n';
        check(amp.uv,0,"UV pole");
        check(amp.ir,0,"IR pole");
        worst_uv=std::max(worst_uv,std::abs(amp.uv));
        if (argc==3) worst_loop=std::max(worst_loop,compare(reference,energy,c,process));

        // Check the crossing signs and final-state Bose symmetry.
        process.set_momenta(p1,p2,p4,p3);
        check(process.amp(),amp.tree,"Outgoing exchange at tree level");
        check(process.loop(),amp.finite,"Outgoing exchange at one loop");
    }
    std::cout<<table.str()<<"Pole cancellation and final-state exchange passed. "
             <<"Maximum |UV residual| = "<<worst_uv<<'\n';
    if (argc==3) std::cout<<"All three signed MadLoop comparisons passed. "
                         <<"Maximum |L - L_MadLoop| = "<<worst_loop<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
#endif
