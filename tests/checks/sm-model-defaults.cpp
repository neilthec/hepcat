#include "model.hpp"
#include "sm_boson_formula.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_open_line.hpp"
#include "sm_symbolic_inputs.hpp"
#ifdef CHECK_DEFAULT_PAIR
#include "sm_gluon_quark.hpp"
#endif
#include <cmath>
#include <iostream>
#include <stdexcept>

// Run exact expressions from one model against a second model in the
// same algebraic scope. This catches embedded numerical masses and
// couplings even if the standard benchmark happens to use those values.
namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using hepcat::loop_sewing::integral::momentum;
using R=long double;
using C=std::complex<R>;
void close(C x,C y,const char* name) {
    if (!(std::abs(x-y)<=2.e-11L*std::max(1.e-8L,std::abs(y)))) {
        std::cerr<<name<<" got "<<x<<" instead of "<<y<<'\n';
        throw std::runtime_error("Input mismatch");
    }
}
void check(const model& base,const model& m) {
    const auto in=model_ew_inputs(m);
    const R as=model_alpha_s(m),pi=std::acos(-1.L);
    const auto a=electroweak(m);
    close(a.inputs().mw,in.mw,"W mass");
    close(a.inputs().mz,in.mz,"Z mass");
    close(a.inputs().mh,in.mh,"Higgs mass");
    close(a.inputs().alpha,in.alpha,"Electric coupling");
    close(a.inputs().scale,in.mz,"Default scale");
    for (unsigned i=0;i<in.masses.size();++i)
        close(a.inputs().masses[i],in.masses[i],"Fermion mass");
    if (symbolic::bindings(m)!=symbolic::bindings(m,in,as))
        throw std::runtime_error("Different model bindings");
    const auto f=sew_fermion(base,"b",fermion_sector::qcd);
    const R mb=in.masses[1];
    const auto expected=fermion_loop(m,in,as).on_shell("b",fermion_sector::qcd);
    const auto actual=fermion_loop(m).on_shell("b",fermion_sector::qcd);
    const auto symbolic=evaluate_fermion(f.mass_ct,m,mb*mb);
    close(actual.mass.finite,expected.mass.finite,"Bottom mass shift");
    close(symbolic.finite,expected.mass.finite,"Symbolic bottom subtraction");
    close(symbolic.uv,expected.mass.uv,"Symbolic UV");
    const auto top=sew_open_line(base,"b","Z");
    const auto v=evaluate_open_line(top,m,in.mz*in.mz);
    close(v.loop_factor,as/(3*pi),"Three-point QCD factor");
    close(v.mass,mb,"Three-point mass");
    const auto q=momentum(in.mh/2,0,0,in.mh/2),r=momentum(in.mh/2,0,0,-in.mh/2);
    const auto x=momentum(0,1,0,0);
    const std::vector<boson_end> legs={{"h",momentum(-in.mh,0,0,0),{}},{"G.+",q,x},{"G.-",r,x}};
    const boson_formula gg(m,{"h","G.+","G.-"},ew_sector::fermions,"t");
    const auto num=boson_loops(m).proper(legs,{16,0,1000000,ew_sector::fermions,"t"});
    const auto exact=gg.evaluate(legs);
    const auto alt=gg.evaluate(legs,in,{in.scale,16},as);
    close(num.loop.finite,alt.loop.finite,"Closed three-point product");
    close(exact.loop.finite,alt.loop.finite,"Three-point default parameters");
#ifdef CHECK_DEFAULT_PAIR
    const auto expr=sew_gluon_quark(base,"GA","b",'x','y',-1,1).at(0);
    moment_detail::tensor_event event(m,in,250000.L,-.4L,as);
    const auto point=gluon_quark(m,"GA","b",in).evaluate(250000.L,-.4L);
    const auto& fixed=point.linear.at({'x','y',-1,1}).at(0);
    const auto loop=event.evaluate_laurent(expr.qcd);
    close(event.evaluate(expr.tree).finite,fixed.tree,"Four-point tree");
    close(loop.ir2,fixed.qcd.ir2,"Four-point double IR pole");
    close(loop.ir,fixed.qcd.ir,"Four-point single IR pole");
    close(loop.finite,fixed.qcd.finite,"Four-point complex virtual");
    close(loop.ir2,-3*as/(4*pi)*fixed.tree,"Four-point normalization");
#endif
}
} // namespace
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Expected model and alternate input directories");
    const model base(argv[1],1,"SM",4),other(argv[2],1,"SM",4);
    const auto v=model_ew_inputs(other);
    close(v.mw,79.L,"Alternate MW");
    close(v.mz,79.L/std::sqrt(1-.436L*.436L),"Alternate MZ");
    close(v.mh,132.L,"Alternate Mh");
    close(v.masses[1],5.1L,"Alternate bottom mass");
    close(v.alpha,.3345L*.3345L/(4*std::acos(-1.L)),"Alternate alpha");
    close(model_alpha_s(other),.9L*.9L/(4*std::acos(-1.L)),"Alternate strong coupling");
    check(base,base);
    check(base,other);
    std::cout<<"SM inputs and symbolic projections agree at two parameter sets\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
