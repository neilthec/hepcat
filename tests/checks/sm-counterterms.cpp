#include "sm_counterterms.hpp"
#include "loop_sewing.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using V=ct_value;
using C=ct_value::number;
using R=long double;
using ends=sm_counterterms::fields;

unsigned comparisons=0;
R worst=0;
void check(const std::string& test,C result,C expected) {
    const R err=std::abs(result-expected)/std::max(R(1),std::abs(expected));
    if (!(err<1.e-10L)) {
        std::cerr<<test<<" got "<<result<<" expected "<<expected<<'\n';
        throw std::runtime_error("Incorrect counterterm");
    }
    ++comparisons;
    worst=std::max(worst,err);
}
void compare(const std::string& test,V result,V expected) {
    check(test+" Born",result.tree,expected.tree);
    check(test+" UV",result.uv,expected.uv);
    check(test+" IR",result.ir,expected.ir);
    check(test+" finite",result.finite,expected.finite);
}

void products() {
    const V x{0,1,2,C(1,3)}, y{C(3,1),2,3,C(1,2)};
    compare("Zero factor",x*y,{0,C(3,1),C(6,2),C(0,10)});
    compare("Loop times loop",x*x,{});
    compare("Integer power",ct_power(y,-2)*y*y,1);
    compare("Root",ct_sqrt(y)*ct_sqrt(y),y);
    compare("Reciprocal",y/y,1);
}

// A prescribed variation of e tests every term at once. At n points
// any electroweak tree with fixed masses has degree n-2 in e.
void homogeneity(const model& sm,const generation::matched_vertices& blocks) {
    sm_counterterms::matter matter;
    for (const auto& p:sm.particles()) if (p.spin2==1) matter[p.name]={};
    ew_constants d;
    d.charge={1,-2,3};
    sm_counterterms vary(sm,{},d,.118L,{},matter);
    using names=std::vector<std::string>;
    for (const auto& process:{names{"e","E","A.+","A.-"},names{"e","E","Z","h"},
                             names{"e","E","m","M","A.+"},names{"h","h","h","h","h","h"}}) {
        std::size_t n=0;
        const auto amp=generation::sew_matched_trees(blocks,process,n);
        std::vector<R> masses;
        for (const auto& name:process) masses.push_back(vary.mass(name).tree.real());
        const auto point=validation::sample_point(masses,871);
        const auto got=vary.differentiate(amp,point);
        if (!n || std::abs(got.tree)<1.e-20L) throw std::runtime_error("Vacuous e test");
        compare("Homogeneous tree",got,got.tree*(1+R(process.size()-2)*V::variation(d.charge)));
    }
}

// At fixed momenta differentiate the three channel denominators explicitly.
// Account for the shift of the scalar potential separately from that of
// the pole mass. External states carry four factors of 1+delta Z/2.
void higgs(const sm_counterterms& ct,const ew_constants& d,const ew_inputs& in,
           const generation::matched_vertices& blocks) {
    const R h=in.mh*in.mh;
    const R v=2*in.mw*std::sqrt((1-in.mw/in.mz)*(1+in.mw/in.mz)/(4*std::acos(-1.L)*in.alpha));
    const R c3=-3*h/v,c4=c3/v;
    const auto dv=V::variation(d.vev),dh=V::variation(d.mh2);
    const auto dt=V::variation(d.tadpole)/(v*h), dz=V::variation(d.hh);
    compare("Cubic potential",ct.scalar_potential(3),c3*(1+dh/h-dv+dt));
    compare("Quartic potential",ct.scalar_potential(4),c4*(1+V::variation(d.quartic)));
    std::size_t n=0;
    const auto tree=generation::sew_matched_trees(blocks,{"h","h","h","h"},n);
    if (!n) throw std::runtime_error("No four-Higgs sewings");
    for (unsigned seed=70;seed<78;++seed) {
        const auto point=validation::sample_point({in.mh,in.mh,in.mh,in.mh},seed);
        R sum=0,squares=0;
        auto inserted=ct.insert({{"h"},{"h"},{"h"},{"h"}},[&](const ends&) {
            auto pair=ct.scalar_potential(3);
            auto out=ct.scalar_potential(4);
            for (unsigned i=1;i<=3;++i) {
                const R s=2*(h+point.scalar_products[i]);
                out=out-pair*pair*ct.pole(s,"h");
                sum+=1/(s-h);
                squares+=1/((s-h)*(s-h));
            }
            return out;
        });
        const R born=c4-c3*c3*sum;
        const auto explicit_change=(dh/h-2*dv)*c4-c3*c3*(2*(dh/h-dv)*sum+dh*squares);
        compare("Higgs exchange, explicit parameters",ct.differentiate(tree,point),born+explicit_change);
        compare("Higgs exchange, full insertions",inserted,
                born+explicit_change+2*dz*born+dt*(c4-2*c3*c3*sum));
    }
}

void neutral(const model& sm,const sm_counterterms& ct,const ew_constants& d,const ew_inputs& in) {
    const auto e=ct.parameter("EE"),s=ct.parameter("SW"),c=ct.parameter("CW");
    const auto electron=fermion_loop(sm,in,.118L).on_shell("e");
    const auto z=e*ct.parameter("gRe")/(2*s*c);
    // Right-handed electron on the particle square and antiparticle angle
    // ends. At fixed open dyad the photon and Z couplings are -e and e*s/c.
    const auto current=[&](const ends& fields) {return fields[2].field=="Z" ? z : -e;};
    ends legs{{"e",ct_end::square},{"E",ct_end::angle},{"A.+"}};
    compare("Thomson cancellation",ct.insert(legs,current),
            (-e.tree)*(1+V::variation(electron.right)));
    legs[2].field="Z";
    const auto want=z+z.tree*(V::variation(d.zz)/2+V::variation(electron.right))
                      -e.tree*V::variation(d.az)/2;
    compare("Photon into Z",ct.insert(legs,current),want);
    const C factor(1.5L,-1.25L);
    const auto radiative=ct.insert({{"h"},{"Z"},{"A.-"}},[&](const ends& fields) {
        // The tree vanishes for ZA, but one neutral replacement exposes ZZ.
        return (fields[1].field=="Z" && fields[2].field=="Z") ? factor*e : V{};
    });
    compare("Zero Born with mixing",radiative,factor*e.tree*V::variation(d.za)/2);
    compare("Mixed neutral product",
            ct.insert({{"A.+"},{"Z"}},[&](const ends& f) {
                return f[0].field=="Z" ? V(2) : f[1].field=="A" ? V(3) : V(0);
            }),V::variation(d.za)+1.5L*V::variation(d.az));
}

// The proper Yukawa triangles and boxes have logarithmic UV terms.
// The alternating dyads in the box reduce to (det L)^2 times the
// identity. In the triangle any one of three links can supply the mass,
// leaving one determinant. The two starting spinor types each give
// tr(I)=2. No integrated reference value enters this comparison.
void yukawa_poles(const model& sm,const ew_inputs& in) {
    const auto ct=sm_counterterms::closed_fermions(sm,in);
    const loop_sewing::planner generate(sm);
    const R pi=std::acos(-1.L);
    const R v=2*in.mw*std::sqrt((1-in.mw/in.mz)*(1+in.mw/in.mz)/(4*pi*in.alpha));
    loop_sewing::options opt;
    opt.proper_only=true;
    for (unsigned n:{3u,4u}) {
        const auto term=ct.insert(ends(n,{"h"}),[&](const ends&) {return ct.scalar_potential(n);});
        unsigned count=0;
        R pole=0;
        generate.for_each_configuration(loop_sewing::species(n,"h"),
            [&](const loop_sewing::configuration& c) {
                if (!c.loop.closed_fermion) return true;
                const auto& field=c.loop.corners.front().next;
                const R m=ct.mass(field).tree.real();
                const R trace=n==3 ? 3*4*m : 4;
                pole+=c.sign()*sm.particle(field).color*trace*std::pow(m/v,n)
                    /(16*pi*pi*c.loop.symmetry_divisor);
                ++count;
                return true;
            },opt);
        if (count!=(n==3?18:54) || !pole) throw std::runtime_error("Missing Yukawa cycles");
        std::cout<<n<<" Higgs ends, proper closed fermion UV "<<pole
                 <<", insertion UV "<<term.uv.real()<<"\n";
        check("Closed Yukawa UV cancellation",term.uv,-pole);
    }
}

void strong(const model& sm,const generation::matched_vertices& blocks) {
    sm_counterterms::matter matter;
    for (const auto& p:sm.particles()) if (p.spin2==1) matter[p.name]={};
    const ew_inputs in;
    const qcd_constants qcd{{1,-2,3},{}};
    const sm_counterterms ct(sm,in,{},.118L,qcd,matter);
    std::size_t count=0;
    const auto tree=generation::sew_matched_trees(blocks,{"u","U","G.+","G.-"},count);
    bool nonzero=false;
    auto p=validation::sample_point({in.masses[4],in.masses[4],0,0},172);
    for (unsigned seed=100;seed<150 && !nonzero;++seed) {
        p.change_colors(seed);
        const auto t=ct.differentiate(tree,p,{3,-3,8,8});
        if (std::abs(t.tree)<1.e-12L) continue;
        compare("Colored tree",t,t.tree*(1+2*V::variation(qcd.coupling)));
        nonzero=true;
    }
    if (!count || !nonzero) throw std::runtime_error("Vacuous color test");

    // On a massless quark, the scaleless QCD field variation contains
    // cancelling UV and IR poles. Retain their separate coefficients.
    ew_inputs light;
    light.masses[4]=0;
    const auto f=fermion_loop(sm,light,.118L).on_shell("u",fermion_sector::qcd);
    matter["u"]=f;
    const sm_counterterms massless(sm,light,{},.118L,{},matter);
    const auto vertex=massless.insert({{"u",ct_end::angle},{"U",ct_end::square},{"Z"}},
                                      [](const ends&){return V(1);});
    const R w=.118L/(3*std::acos(-1.L));
    compare("Massless QCD external pair",vertex,{1,-w,w,0});
}

// Differentiate without masses or numerical counterterms, then substitute
// the on-shell Laurent coefficients. The direct route seeds each dependent
// parameter numerically, so the paths also test the model function chain.
void symbolic(const model& sm,const generation::matched_vertices& blocks) {
    using names=std::vector<std::string>;
    for (const auto& legs:{names{"ne","Ne","nm","Nm"},names{"e","E","A.+","A.-"},names{"e","E","Z","h"},
                           names{"e","E","m","M","A.+"},names{"h","h","h","h"}}) {
        std::size_t count=0;
        const auto tree=generation::sew_matched_trees(blocks,legs,count);
        const auto derivative=symbolic_parameter_variation(sm,legs,tree);
        const auto tex=derivative.latex();
        if (!count || tex.find("DeltaEE")==std::string::npos)
            throw std::runtime_error("Missing symbolic charge variation");
        if (legs[2]=="nm" && (tex.find("DeltaSW")==std::string::npos ||
                tex.find("DeltaMW")==std::string::npos || tex.find("DeltaMZ")!=std::string::npos))
            throw std::runtime_error("Expected independent variables of MZ");
        for (unsigned i=0;i<2;++i) {
            ew_inputs in;
            if (i) { in.mw=78.5L; in.mz=92.5L; in.mh=195; in.scale=143; in.alpha=1/128.L; }
            const auto ct=sm_counterterms::on_shell(sm,in,.118L,qcd_constants::msbar(.118L,6,{}));
            std::vector<R> masses;
            for (const auto& leg:legs) masses.push_back(ct.mass(leg).tree.real());
            const auto point=validation::sample_point(masses,1823+i);
            const auto symbolic=ct.evaluate_variation(derivative,point);
            auto direct=ct.differentiate(tree,point);
            if (legs[2]=="nm") {
                const auto d=electroweak(sm,in).on_shell();
                const auto w=V::variation;
                const R s12=2*point.scalar_products[1];
                const auto& a=point.angles;
                const auto& b=point.squares;
                const C angle13=a[0][1]*a[2][0]-a[0][0]*a[2][1];
                const C square24=b[1][0]*b[3][1]-b[1][1]*b[3][0];
                const R cw=in.mw/in.mz,sw2=(1-cw)*(1+cw);
                const C born=-2*std::acos(-1.L)*in.alpha*angle13*square24/(cw*cw*sw2*(s12-in.mz*in.mz));
                check("Neutrino Born spinor products",direct.tree,born);
                const auto expected=2*(w(d.charge)-w(d.sine)-w(d.cosine))+w(d.mz2)/(s12-in.mz*in.mz);
                if (std::abs(direct.tree)<1.e-14L) throw std::runtime_error("Vacuous neutrino amplitude");
                compare("Reduced neutral-current formula",symbolic,born*expected);
                const auto angle=ct_end::angle, square=ct_end::square;
                const auto amplitude=ct.insert({{"ne",angle},{"Ne",square},{"nm",angle},{"Nm",square}},
                    [&](const ends&) { return direct.tree+symbolic; });
                const auto f=fermion_loop(sm,in,.118L);
                compare("Neutral current with external ends",amplitude,
                        direct.tree*(1+expected+w(f.on_shell("ne").left)+w(f.on_shell("nm").left)));
                std::cout<<"Neutral tree "<<direct.tree<<", parameter variation UV "<<symbolic.uv
                         <<", IR "<<symbolic.ir<<", finite "<<symbolic.finite<<"\n";
            }
            direct.tree=0;
            compare("Symbolic variation and numerical seed",symbolic,direct);
        }
    }
}

void run(const model& sm) {
    products();
    const ew_inputs in;
    const auto d=electroweak(sm,in).on_shell();
    const auto qcd=qcd_constants::msbar(.118L,6,{1,2,3});
    const auto ct=sm_counterterms::on_shell(sm,in,.118L,qcd);
    const auto prepared=make_sewing_model(sm);
    symbolic(sm,prepared.blocks);
    compare("Derived neutral mass",ct_power(ct.mass("Z"),2),in.mz*in.mz+V::variation(d.mz2));
    compare("Weak coupling",ct.parameter("EE")/ct.parameter("SW"),
            (ct.parameter("EE").tree/ct.parameter("SW").tree)*(1+V::variation(d.weak)));
    compare("Explicit strong variation",
            ct.insert({{"G.+"},{"G.-"},{"G.+"}},[&](const ends&) {return ct.parameter("GG");}),
            std::sqrt(4*std::acos(-1.L)*.118L)*(1+V::variation(qcd.coupling)+1.5L*V::variation(qcd.gluon)));
    const auto top=fermion_loop(sm,in,.118L).on_shell("t");
    compare("Top mass",ct.mass("T"),in.masses[0]+V::variation(top.mass));
    const auto charged=ct.insert({{"t",ct_end::angle},{"B",ct_end::square},{"W-"}},
                                 [&](const ends&) { return ct.parameter("EE")/ct.parameter("SW"); });
    const auto bottom=fermion_loop(sm,in,.118L).on_shell("b");
    compare("Charged current",charged,(ct.parameter("EE").tree/ct.parameter("SW").tree)
            *(1+V::variation(d.weak)+.5L*(V::variation(top.left)+V::variation(bottom.left)+V::variation(d.ww))));
    neutral(sm,ct,d,in);
    yukawa_poles(sm,in);
    strong(sm,prepared.blocks);
    higgs(ct,d,in,prepared.blocks);
    homogeneity(sm,prepared.blocks);
    bool rejected=false;
    try { ct.insert({{"t"}},[](const ends&){return V(1);}); }
    catch(const std::invalid_argument&) {rejected=true;}
    if (!rejected) throw std::runtime_error("Accepted a fermion without its chiral end");
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Expected models directory");
    run(hepcat::model(argv[1],1,"SM",4));
    std::cout<<comparisons<<" tree and counterterm components, max scaled error "<<worst<<"\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
