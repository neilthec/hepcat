/*
   Light by light scattering. Run from the HEPCAT root with GMP and SPINAS.
   Compile the symbolic formula once, then select momenta and physical
   helicities at run time. The signed comparison point lies below threshold.

   b="$PWD/tests/results/full-sm-loop"
   out="$PWD/tests/results/qed-loop-spinas"
   sp="$HOME/code/spinas"
   cmake -S "$sp" -B "$sp/build" -DPRECISION_TYPE=LONG_DOUBLE
   cmake --build "$sp/build" --target spinas_static -j2
   cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
   cmake --build "$b" --target hepcat_qed_loop -j2

   # With Homebrew, set CPATH and LIBRARY_PATH to the GMP include and lib directories.
   mkdir -p "$out"
   c++ -std=c++17 -Icsource -DHEPCAT_EMIT_QED4 tests/QED-loop-spinas.cpp \
       -L"$b" -lhepcat_qed_loop -lhepcat_reduce -lgmpxx -lgmp -o "$out/emit"
   "$out/emit" "$out/qed4.hpp"
   c++ -std=c++17 -O0 -DWITH_LONG_DOUBLE -Icsource -I"$out" -I"$sp/include" \
       tests/QED-loop-spinas.cpp "$sp/build/libspinas.a" -L"$b" \
       -lhepcat_qed_loop -lhepcat_reduce -lgmpxx -lgmp -o "$out/photons"
   "$out/photons" models
*/
#include "qed_loop_formula.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>

#ifdef HEPCAT_EMIT_QED4
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Usage: emit output.hpp");
    using namespace hepcat::qed_loop;
    const loop_formula formula(std::vector<leg>(4,leg::photon));
    std::ofstream out(argv[1]);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    formula.write_cpp(out);
    out.close();
    std::cout<<"Derived "<<formula.cycles()<<" cycles and generated "<<argv[1]<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
#else
#include "qed4.hpp" // From the first compilation above.
#include "qed_loop_spinas.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>

namespace {
using namespace hepcat::qed_loop;
void check(value x,value y,real limit,const char* where) {
    if (!(std::abs(x-y)<limit)) {
        std::cerr<<where<<" gave "<<x<<", expected "<<y<<'\n';
        throw std::runtime_error("Light by light comparison failed");
    }
}
}

int main(int argc,char** argv) try {
    const auto path=argc>1?argv[1]:"models";
    const hepcat::model vertices(path,3,"QED",3), catalog(path,4,"QED",4);
    const one_loop engine(vertices,catalog,{1,.6L,.5L,8,3});
    const real scale=16*std::pow(std::acos(-1.L),2)/std::pow(engine.inputs().charge,4);
    const std::vector<spinas_photons::four_momentum> momenta{
        {.5L,0,0,.5L},{.5L,0,0,-.5L},{.5L,.4L,0,.3L},{.5L,-.4L,0,-.3L}};
    const spinas_photons event(momenta);
    auto check_crossing=[](const auto& state,const auto& p) {
        const auto crossed=state.states({1,1,1,1});
        for (unsigned i=0;i<4;++i)
            for (unsigned j=0;j<4;++j)
                check(crossed[i].p[j],i<2?p[i][j]:-p[i][j],1e-14L,"Photon crossing");
    };
    check_crossing(event,momenta);

    real worst=0;
    value physical{};
    std::cout<<std::setprecision(12)<<"Physical helicities     amplitude in units of e^4/(16 pi^2)\n";
    for (unsigned mask=0;mask<16;++mask) {
        std::vector<int> h;
        for (unsigned j=0;j<4;++j) h.push_back((mask>>j)&1?-1:1);
        const auto generated=event.prepare(qed_AAAA,engine,h);
        const auto direct=engine.prepare(event.states(h));
        if (generated.cycles()!=6 || generated.dimension()!=3) throw std::runtime_error("Missing cycles");
        const auto x=generated.evaluate(10)*scale, y=direct.evaluate(10)*scale;
        check(x,y,1e-9L,"Generated and direct spin sums");
        worst=std::max(worst,std::abs(x-y));
        if (mask==0) physical=x;
        for (unsigned j=0;j<4;++j) std::cout<<(j==2?" -> ":"")<<(h[j]==1?'+':'-');
        std::cout<<"               "<<x<<'\n';
    }
    // Physical ++ -> ++ is ++-- with all momenta incoming. This is the
    // signed point used in qed_loop_higher_tests.cpp.
    const auto refined=event.prepare(qed_AAAA,engine,{1,1,1,1}).evaluate(14)*scale;
    check(physical,refined,1e-9L,"Gauss refinement");
    check(refined,.2622352481785445L,1e-11L,"Signed ++ -> ++ amplitude");
    std::cout<<std::setprecision(16)<<"Refined ++ -> ++ amplitude "<<refined<<'\n';

    // Rotate the outgoing momenta about the beam to test complex spinors.
    auto rotated=momenta;
    rotated[2]={.5L,.24L,.32L,.3L};
    rotated[3]={.5L,-.24L,-.32L,-.3L};
    const spinas_photons other(rotated);
    check_crossing(other,rotated);
    const auto z=other.prepare(qed_AAAA,engine,{1,1,1,1}).evaluate(10)*scale;
    check(std::abs(z),std::abs(physical),1e-9L,"Rotation of the scattering plane");
    check(z,engine.prepare(other.states({1,1,1,1})).evaluate(10)*scale,1e-9L,"Complex spinors");
    std::cout<<"Passed all 16 helicities. Maximum absolute difference "<<worst<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
#endif
