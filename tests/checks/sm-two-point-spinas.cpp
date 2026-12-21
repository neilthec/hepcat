// Compare the compiled end products with the unevaluated expressions.
// Exercise the SPINAS matrices and brackets at both signs of the transfer.
#include "two.hpp"
#include "sm_boson_formula.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_two_point_spinas.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace {
using namespace two_project;
using hepcat::loop_sewing::integral::momentum;
real worst=0;
unsigned checks=0;
void check(complex a,complex b,const std::string& where,real tol=5e-11L) {
    const real err=std::abs(a-b)/std::max({1.L,std::abs(a),std::abs(b)});
    if (!(err<tol)) {
        std::cerr<<where<<"    "<<a<<" vs "<<b<<" ("<<err<<")\n";
        throw std::runtime_error("SPINAS two-point mismatch");
    }
    ++checks;
    worst=std::max(worst,err);
}
void check(const ct_value& a,const ct_value& b,const std::string& where) {
    check(a.uv,b.uv,where+" UV");
    check(a.ir,b.ir,where+" IR");
    check(a.finite,b.finite,where+" finite");
}

void test(const hepcat::model& sm) {
    const auto in=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    const insertions loop(sm);
    const real a[]={20,0,0,20},b[]={20,0,0,-20},c[]={5,3,4,0},d[]={5,0,3,4};
    particle p(a,0),q(b,0),i(c,0),j(d,0);
    const auto gg=sew_gluon_two(sm);
    for (auto dir:{crossing::difference,crossing::sum}) {
        const real sign=dir==crossing::sum ? 1 : -1;
        const transfer k(p,q,dir);
        check(complex(k.s),1600*sign,"Invariant");
        const auto G=loop.gluon(k);
        auto compare=[&](const auto& f,const ct_value& v) {
            check(v,evaluate_gluon_two(f,sm,k.s,in.scale,alpha),"Color projection");
        };
        compare(gg.gauge,G.gauge);
        compare(gg.quarks,G.quarks);
        compare(gg.total,G.total);
        const complex B{-.3,.7};
        check(loop.exchange(k,B).finite,-B*G.total.finite,"Gluon exchange sign");
        auto chain=[&](bool angle) {
            spinas::sproduct u(angle,&i,&p,&j),v(angle,&i,&q,&j);
            return u.v()+sign*v.v();
        };
        spinas::sproduct ai(true,&i,&j),si(false,&i,&j);
        unsigned n=0;
        for (const auto& f:sm.particles()) if (f.spin2==1) {
            ++n;
            const auto e=sew_fermion(sm,f.name);
            const auto line=loop.contract(f.name,k,i.langle(),i.lsquare(),j.rangle(),j.rsquare());
            auto coeff=[&](const auto& expr) {
                return ct_value::variation(evaluate_fermion(expr,sm,k.s,in,alpha));
            };
            check(line.angle_square,ct_value(chain(true))*coeff(e.left),f.name+" angle-square");
            check(line.square_angle,ct_value(chain(false))*coeff(e.right),f.name+" square-angle");
            check(line.angle_angle,ct_value(ai.v())*coeff(e.scalar),f.name+" angle-angle");
            check(line.square_square,ct_value(si.v())*coeff(e.scalar),f.name+" square-square");
        }
        if (n!=12) throw std::runtime_error("Incomplete model-1 matter");
    }
    for (auto [x,y]:{std::pair{"A","h"},{"Z","h"},{"A","G"},{"Z","G"},{"h","G"}})
        check(loop.mixed(y,x),{},std::string(x)+y);
    bool rejected=false;
    try { (void)two_point_formula(sm,"ZZ.not_a_coefficient"); }
    catch (const std::invalid_argument&) {rejected=true;}
    if (!rejected) throw std::runtime_error("A missing expression is not a proved zero");
    rejected=false;
    try { (void)loop.gluon(transfer(p,p,crossing::difference)); }
    catch (const std::invalid_argument&) {rejected=true;}
    if (!rejected) throw std::runtime_error("Undefined gluon projection was accepted");
    std::cout<<checks<<" signed checks of matter, mixed and gluon coefficients. Maximum "<<worst<<'\n';

    // Compare the rational and logarithmic parts of the integrated
    // open dyad to the separately reduced transverse coefficient.
    const transfer k(p,q,crossing::difference);
    const auto x=momentum(0,1,0,0),y=momentum(0,-1,0,0);
    struct state { ew_channel ch;std::string a,b; };
    worst=0;
    checks=0;
    for (const auto& v:{state{ew_channel::aa,"A.+","A.-"},{ew_channel::az,"A.+","Z"},
                       {ew_channel::zz,"Z","Z"},{ew_channel::ww,"W+","W-"},{ew_channel::hh,"h","h"}}) {
        const auto value=loop.boson(v.ch,k).transverse;
        const boson_formula f(sm,{v.a,v.b});
        const auto sign=v.ch==ew_channel::hh?1.L:-1.L;
        const std::vector<boson_end> external{{v.a,momentum(0,0,0,40),x},{v.b,momentum(0,0,0,-40),y}};
        auto eval=[&](unsigned n) {
            const auto a=f.evaluate(external,in,{in.scale,n},alpha).loop;
            check(sign*a.uv,value.uv,v.a+v.b+" UV");
            return sign*a.finite;
        };
        const auto r=eval(256),s=eval(512);
        const auto extrap=s+(s-r)/(std::pow(512.5L/256.5L,2)-1);
        check(extrap,value.finite,v.a+v.b+" finite",2.e-10L);
    }
    std::cout<<checks<<" independent quadrature checks of the electroweak products. Maximum "<<worst<<'\n';
}
}

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply model directory");
    std::cout<<std::setprecision(14);
    test(hepcat::model(argv[1],1,"SM",4));
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
