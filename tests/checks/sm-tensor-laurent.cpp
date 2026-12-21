#include "model.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_tensor_event.hpp"
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
using C=ct_value::number;
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Use models");
    const model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    moment_detail::tensor_event e(sm,in,90000,.3L,model_alpha_s(sm));
    auto amp=[](const std::string& input) {
        return amp_expression(input,{"0","0","0","0"});
    };
    auto run=[&](const std::string& input) {
        return e.evaluate_laurent(amp(input));
    };
    auto check=[](const char* id,const moment_detail::tensor_laurent& result,
                  C uv,C ir2,C ir,C finite) {
        const auto close=[](C a,C b){return std::abs(a-b)<=1.e-12L*(1.e-8L+std::abs(b));};
        if (!close(result.uv,uv) || !close(result.ir2,ir2) || !close(result.ir,ir) || !close(result.finite,finite)) {
            std::cerr<<id<<" got "<<result.uv<<' '<<result.ir2<<' '<<result.ir<<' '<<result.finite
                     <<"\nExpected "<<uv<<' '<<ir2<<' '<<ir<<' '<<finite<<'\n';
            throw std::runtime_error("Incorrect tensor Laurent coefficients");
        }
    };
    check("mass log at a spectator threshold",run("LoopPairMassLog[150,LoopS]"),0,0,0,2*std::log(in.scale/150.L));
    const std::string tri="LoopPairC[0,0,0,0,LoopS,0,0,0]";
    const auto c=run(tri);
    const auto b=run("LoopPairB[0,0,0,0,0]");
    const auto d=run("LoopPairD[0,0,0,0,0,0,LoopS,-30000,0,0,0,0]");
    const auto r=run("LoopPairMoment[4,0,1,0,0,0,0,0,LoopS,-30000,0,0,0,0]");
    const auto L=C{2*std::log(in.scale/300.L),std::acos(-1.L)};
    const auto M=C{std::log(in.scale*in.scale/30000.L),0};
    const C st=-90000.L*30000.L;
    check("massless C",c,0,1/90000.L,L/90000.L,L*L/180000.L);
    check("massless D",d,0,4.L/st,2.L*(L+M)/st,(2.L*L*M-std::acos(-1.L)*std::acos(-1.L))/st);
    check("pinched D",r,0,-1/30000.L,-M/30000.L,-M*M/60000.L);
    check("scaleless B",b,1,0,-1,0);
    check("D^2 C",run("Times[Power[D,2],"+tri+"]"),0,16.L*c.ir2,16.L*c.ir-16.L*c.ir2,
          16.L*c.finite-16.L*c.ir+4.L*c.ir2);
    check("D^-1 C",run("Times[Power[D,-1],"+tri+"]"),0,c.ir2/4.L,c.ir/4.L+c.ir2/8.L,
          c.finite/4.L+c.ir/8.L+c.ir2/16.L);
    check("(D-4)^2 C",run("Times[Power[Plus[D,-4],2],"+tri+"]"),0,0,0,4.L*c.ir2);
    check("contracted C",run("LoopPairMoment[3,0,0,0,0,0,LoopS,0,0,0]"),0,c.ir2,c.ir,c.finite);
    check("manual",run("Times[Power[LoopEpsilon,-2],Power[D,2]]"),0,16,-16,4);
    check("spin",e.evaluate_laurent(moment_detail::prepared_tensor(amp("Times[Power[LoopInputSpin,2],"+tri+"]")),
                    {},{{"LoopInputSpin",-2}}),0,4.L*c.ir2,4.L*c.ir,4.L*c.finite);
    try { (void)e.evaluate(amp(tri)); throw std::runtime_error("Silently discarded a double pole"); }
    catch (const std::domain_error&) {}
    std::cout<<"Double poles and finite dimension terms checked\n";
} catch (const std::exception& error) {std::cerr<<error.what()<<'\n'; return 1;}
