#include "sm_pair_weak.hpp"
#include "model.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply models directory");
    const model sm(argv[1],1,"SM",4);
    const auto input=model_ew_inputs(sm);
    R worst{},scaled{};
    int checks=0;
    for (std::string field:{"t","b","m"}) {
        auto heavy=input;
        heavy.masses[6]=35;
        heavy.scale*=1.7L;
        const weak_pair first(sm,"e",field,input),second(sm,"e",field,heavy);
        const auto point=first.evaluate(250000,.3L),stress=second.evaluate(160000,-.64L);
        for (int i=0;i<16;++i) {
            std::array<int,4> h;
            for (unsigned j=0;j<4;++j) h[j]=(i&(8>>j))?1:-1;
            const auto form=sew_pair_weak(sm,"e",field,h);
            for (bool large:{false,true}) {
                const auto ref=(large?stress:point).helicity(h);
                auto test=[&](const char* name,const amp_expression& e,ct_value x) {
                    const auto got=evaluate_pair_weak(e,sm,large?heavy:input,
                                                      large?160000:250000,large?-.64L:.3L);
                    const R scale=std::max({1.e-7L,std::abs(x.finite),std::abs(x.uv)});
                    const auto diff=std::max({std::abs(got.finite-x.finite),std::abs(got.uv-x.uv),
                                             std::abs(got.ir-x.ir)});
                    if (!(diff<5.e-11L*scale+2.e-14L)) {
                        std::cerr<<std::setprecision(16)<<field<<" "<<i<<" "<<large<<" "<<name
                                 <<" finite "<<got.finite<<" vs "<<x.finite
                                 <<" UV "<<got.uv<<" vs "<<x.uv<<" diff "<<diff<<'\n';
                        throw std::runtime_error("Symbolic replay mismatch");
                    }
                    worst=std::max(worst,diff);
                    scaled=std::max(scaled,diff/scale);
                    ++checks;
                };
                test("born",form.born,{{},{},{},ref.born});
                test("bosonic",form.bosonic,ref.bosonic);
                test("external",form.external,ref.external);
                test("box",form.boxes,ref.boxes);
                test("fermion_vertex",form.fermion_vertex,ref.fermion_vertex);
                test("boson_vertex",form.boson_vertex,ref.boson_vertex);
                test("closed",form.closed,ref.closed);
                test("total",form.loop,ref.loop);
            }
        }
    }
    if (checks!=768) throw std::logic_error("Incomplete symbolic comparison");
    std::cout<<std::setprecision(8)<<checks<<" symbolic replays over 48 helicity formulas at two points."
             <<" Max absolute residual "<<worst<<", scaled "<<scaled<<"\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
