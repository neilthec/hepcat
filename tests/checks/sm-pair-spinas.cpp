// Compiled against a fresh generated project by sm-pair-spinas.cmake.
#include "pair.hpp"
#ifdef PAIR_NLO
#include "pair_nlo.hpp"
#elif defined(PAIR_PHOTONIC)
#include "pair_closed.hpp"
#include "sm_pair_spinas.hpp"
#include "model.hpp"
#endif

#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
using R=ldouble;

void check(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

R compare(R x,R y,const std::string& label,R tolerance=1.e-11L) {
    const R discrepancy=std::abs(x-y);
    if (!(discrepancy<=tolerance*std::abs(y)+1.e-20L)) {
        std::cerr<<std::setprecision(16)<<label<<"  observed "<<x<<"  expected "<<y<<'\n';
        throw std::runtime_error("Generated matrix element disagreement");
    }
    return y?discrepancy/std::abs(y):discrepancy;
}

template<class F> void events(const std::string& file,int expected,F test,
                              const std::string& channel="et") {
    std::ifstream input(file);
    std::string line;
    check(bool(std::getline(input,line)),"Missing "+file);
    int count=0;
    const auto prefix=channel+",";
    while(std::getline(input,line)) {
        if (line.rfind(prefix,0)!=0) continue;
        auto values=line.substr(prefix.size());
        std::replace(values.begin(),values.end(),',',' ');
        std::istringstream row(values);
        count+=test(row,line);
        check(!row.fail(),"Invalid reference row in "+file);
    }
    check(count==expected,"Incomplete comparison with "+file);
}

void born_point(pair_project::pair& p,R e,R z) {
    const R b=std::sqrt(e*e/4-p.beam_mass()*p.beam_mass()),q=std::sqrt(e*e/4-p.mass()*p.mass());
    const R a1[]={e/2,0,0,b},a2[]={e/2,0,0,-b};
    const R a3[]={e/2,q*std::sqrt(1-z*z),0,q*z},a4[]={e/2,-a3[1],0,-a3[3]};
    p.set_momenta(a1,a2,a3,a4);
    compare(p.cosine(),z,"Born scattering angle");
}

void radiation(pair_project::pair& p,const std::string& file) {
    R max_error=0,regular=0;
    events(file,180,[&](auto& row,const std::string& line) {
        R e,r,c,z,phi,total,initial,final,mixed;
        row>>e>>r>>c>>z>>phi>>total>>initial>>final>>mixed;
        const R m=p.mass(),s=e*e,d=r*(s-4*m*m),beta=std::sqrt(1-4*m*m/(s-d));
        const R x=d*(1-beta*c)/2,y=d*(1+beta*c)/2;
        const auto v=p.radiation(s,x,y,z,phi);
        // The independent double-precision result loses digits in a
        // difference of two invariants when the photon is soft and collinear.
        const R den=d*(1-std::abs(z))/2;
        const R tolerance=2.e-10L+std::numeric_limits<double>::epsilon()*s/den;
        const R error=compare(v.total,total,line,tolerance);
        max_error=std::max(max_error,error);
        if (den>s*1.e-5L) regular=std::max(regular,error);
        compare(v.initial,initial,line,tolerance);
        compare(v.final,final,line,tolerance);
        compare(v.interference,mixed,line,tolerance*4);
        compare(v.total,v.initial+v.final+v.interference,"Coherence");

        // Independent input convention, five on-shell momenta in the
        // center of mass. The photon is along +z and q has positive px.
        const R eg=d/(2*e),b=std::sqrt(s/4-p.beam_mass()*p.beam_mass());
        const R pt=b*std::sqrt(1-z*z);
        const R a1[]={e/2,pt*std::cos(phi),pt*std::sin(phi),b*z};
        const R a2[]={e/2,-a1[1],-a1[2],-a1[3]};
        const R a3[]={((e-eg)-eg*beta*c)/2,std::sqrt((s-d)/4-m*m)*std::sqrt(1-c*c),0,
                      ((e-eg)*beta*c-eg)/2};
        const R a4[]={e-eg-a3[0],-a3[1],0,-eg-a3[3]},photon[]={eg,0,0,eg};
        compare(p.real_amp2(a1,a2,a3,a4,photon),v.total,"Momentum input",1.e-10L);
        return 1;
    });
    std::cout<<"180 coherent MadGraph radiation points, largest relative difference "<<max_error
             <<", away from soft and collinear limits "<<regular<<'\n';
}
#ifdef PAIR_PHOTONIC
void weak_loop(const hepcat::model& sm,const std::string& references) {
    using namespace hepcat::sm_loop;
    const auto in=model_ew_inputs(sm);
    pair_project::photonic_and_closed p(sm);
    const weak_box_pair direct(sm,pair_project::beam,pair_project::field,in);
    const auto process=std::string(pair_project::beam)+pair_project::field;
    auto check_boxes=[](const auto& x,const auto& y) {
        compare(x.born,y.born,"Weak four-link Born");
        auto piece=[](const ct_value& a,const ct_value& b) {
            for (const auto& pole:{a.uv,a.ir,b.uv,b.ir})
                check(std::abs(pole)<1.e-14L,"Unexpected weak four-link pole");
            compare(a.finite.real(),b.finite.real(),"Weak four-link real part");
            compare(a.finite.imag(),b.finite.imag(),"Weak four-link imaginary part");
        };
        piece(x.neutral,y.neutral);
        piece(x.charged,y.charged);
        piece(x.loop,y.loop);
    };
    for (R z:{-0.64L,0.3L,0.79L}) {
        const R e=z<0?400:z<0.5L?500:750;
        p.set_kinematics(e*e,z);
        const auto generated=p.weak_boxes(),ref=direct.evaluate(e*e,z);
        compare(generated.born,p.amp2(),"SPINAS weak four-link Born");
        check_boxes(generated,ref);
        for (int a:{-1,1}) for (int b:{-1,1}) for (int c:{-1,1}) for (int d:{-1,1})
            check_boxes(generated.helicity({a,b,c,d}),ref.helicity({a,b,c,d}));
    }
    for (const std::string part:{"neutral","charged"}) {
        R worst=0;
        events(references+"/ew-weak-box-madloop/"+part+".csv",21,
               [&](auto& row,const auto& line) {
            R e,z,mu,born,d,single,f;
            row>>e>>z>>mu>>born>>d>>single>>f;
            born_point(p,e,z);
            const auto v=p.weak_boxes();
            const auto& x=part=="neutral"?v.neutral:v.charged;
            compare(p.amp2(),born,line);
            compare(v.born,born,line);
            check(std::abs(d)+std::abs(single)<1.e-14L*born,"Unexpected MadLoop pole");
            compare(x.finite.real(),f,line);
            worst=std::max(worst,std::abs(x.finite.real()-f)/born);
            return 1;
        },process);
        std::cout<<process<<" 21 "<<part<<" weak four-link MadLoop points. Maximum finite difference / Born "
                 <<worst<<'\n';
    }
}

void physical_loop(const char* models,const std::string& references) {
    // The export is a numerical snapshot. Build a separate evaluator
    // directly from the model, changing energy, angle and scale.
    using namespace hepcat::sm_loop;
    const hepcat::model sm(models,1,"SM",4);
    const auto in=model_ew_inputs(sm);
    pair_project::photonic_and_closed p(sm);
    closed_pair closed(sm,"e","t",in);
    compare(p.scale,in.scale,"Default scale");
    auto terms=[](const integrated_photon& a,const integrated_photon& b) {
        compare(a.double_pole,b.double_pole,"Double pole");
        compare(a.single_pole,b.single_pole,"Single pole");
        compare(a.finite,b.finite,"Finite correction");
    };
    R residual=0;
    for (R z:{-0.64L,0.3L,0.79L}) {
        const R e=z<0?400:z<0.5L?500:750;
        const auto k=make_two_mass_photon(sm,"e","t",e*e,in);
        p.set_kinematics(e*e,z);
        const R mu=z<0?in.scale*2:in.scale;
        // Compare all signed spin projections and the summed
        // interferences of the separately requested correction.
        const auto direct=closed.evaluate(e*e,z),generated=p.closed_result();
        auto check_closed=[&](const auto& x,const auto& y){
            compare(x.born,y.born,"Closed-loop Born");
            auto piece=[&](const ct_value& a,const ct_value& b){
                // Each subtracted component must be finite in both
                // evaluations. Test its pole against zero directly.
                for (const auto& pole:{a.uv,a.ir,b.uv,b.ir}) {
                    check(std::abs(pole)<1.e-14L,"Uncancelled closed-fermion pole");
                    residual=std::max(residual,std::abs(pole));
                }
                compare(a.finite.real(),b.finite.real(),"Closed-loop finite real part");
                compare(a.finite.imag(),b.finite.imag(),"Closed-loop finite imaginary part");
            };
            piece(x.photon,y.photon);
            piece(x.mixing,y.mixing);
            piece(x.weak,y.weak);
            piece(x.longitudinal,y.longitudinal);
            piece(x.higgs,y.higgs);
            piece(x.loop,y.loop);
        };
        check_closed(generated,direct);
        compare(generated.born,p.amp2(),"SPINAS closed-loop Born");
        const auto v=evaluate_pair_virtual(k,z,mu);
        const auto out=p.virtual_result(mu);
        compare(out.born,v.born,"Virtual Born");
        compare(p.amp2(),v.born,"SPINAS Born");
        terms(out.initial,v.initial);
        terms(out.final,v.final);
        terms(out.interference,v.interference);
        terms(out.virt,v.virt);
        compare(p.virtual_amp2(mu),v.virt.finite,"Virtual interference");
        for (int a:{-1,1}) for (int b:{-1,1}) for (int c:{-1,1}) for (int d:{-1,1}) {
            check_closed(generated.helicity({a,b,c,d}),direct.helicity({a,b,c,d}));
            const auto& x=out.helicity({a,b,c,d});
            const auto& y=v.helicity({a,b,c,d});
            compare(x.born,y.born,"Signed helicity Born");
            auto spins=[](const auto& lhs,const auto& rhs) {
                for (auto member:{&pair_virtual_result::spin::correction::double_pole,
                                  &pair_virtual_result::spin::correction::single_pole,
                                  &pair_virtual_result::spin::correction::finite}) {
                    const auto v=lhs.*member,w=rhs.*member;
                    compare(v.real(),w.real(),"Real helicity coefficient");
                    compare(v.imag(),w.imag(),"Imaginary helicity coefficient");
                }
            };
            spins(x.initial,y.initial);
            spins(x.final,y.final);
            spins(x.interference,y.interference);
        }
    }

    const R s=500*500;
    const auto k=make_two_mass_photon(sm,"e","t",s,in);
    const auto ref=integrate_photonic_pair(k,in.scale,32);
    const auto rate=p.integrate_photonic_and_closed(s);
    const auto correction=closed.integrate(s);
    compare(rate.closed,correction,"Integrated closed fermions");
    compare(p.closed_correction(s),correction,"Closed fermions only");
    compare(rate.inclusive(),ref.inclusive+correction,"Born counted exactly once");
    const auto& out=rate.photonic;
    compare(out.born,ref.born,"Integrated Born");
    compare(out.inclusive,ref.inclusive,"Integrated photonic rate");
    terms(out.virt,ref.virt);
    terms(out.real,ref.real);
    compare(p.s(),750*750,"Integration changed the two-body event");
    std::cout<<"Photonic and closed-fermion coefficients and rates agree with direct HEPCAT\n"
             <<"Largest residual closed-fermion pole "<<residual<<'\n';

    R closed_worst=0;
    events(references+"/ew-fermion-pair-madloop/neutral.csv",21,
           [&](auto& row,const auto& line) {
        R e,z,mu,b,d,u,f,ctu,ctf,pole,finite;
        row>>e>>z>>mu>>b>>d>>u>>f>>ctu>>ctf>>pole>>finite;
        born_point(p,e,z);
        const auto v=p.closed_result();
        compare(p.amp2(),b,line);
        compare(v.born,b,line);
        compare(v.loop.finite.real(),finite,line);
        closed_worst=std::max(closed_worst,std::abs(v.loop.finite.real()-finite)/b);
        return 1;
    });
    std::cout<<"21 closed-fermion MadLoop points. Maximum finite difference / Born "<<closed_worst<<'\n';

    R largest=0;
    events(references+"/ew-photonic-madloop/neutral_precision.csv",21,
           [&](auto& row,const auto& line) {
        R e,z,mu,b,d,single,f;
        row>>e>>z>>mu>>b>>d>>single>>f;
        born_point(p,e,z);
        const auto sample=p.virtual_result(mu);
        compare(p.amp2(),b,line);
        compare(sample.born,b,line);
        compare(sample.virt.double_pole,d,line);
        compare(sample.virt.single_pole,single,line);
        compare(sample.virt.finite,f,line);
        largest=std::max(largest,std::abs(sample.virt.finite-f)/b);
        return 1;
    });
    std::cout<<"21 massive MadLoop points. Maximum finite difference / Born "<<largest<<'\n';
}
#endif
} // namespace

int main(int argc,char** argv) try {
#ifdef PAIR_PHOTONIC
    check(argc==3 || argc==4,"Expected models, references and an optional second project directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    if (argc==3) {
        check(std::string(pair_project::field)=="b","Missing generated bottom project");
        weak_loop(sm,argv[2]);
        return 0;
    }
    check(std::string(pair_project::field)=="t","Missing generated top project");
    weak_loop(sm,argv[2]);
    hepcat::sm_loop::write_pair_spinas(sm,"e","b",argv[3],hepcat::sm_loop::model_ew_inputs(sm));
#else
    check(argc==3,"Expected model directory and reference data directory");
#endif
    const auto common=std::string(argv[2])+"/ew-charged-pair-madloop/";
    R born=0;
#ifdef PAIR_NLO
    const hepcat::model sm(argv[1],1,"SM",4);
    pair_project::nlo p(sm);
    check(p.beam_mass()==0,"Expected the massless-beam benchmark");
    R finite=0;
    events(std::string(argv[2])+"/ew-pair-madloop/virtual.csv",9,[&](auto& row,const auto& line) {
        R mz,mw,mh,mt,mb,mu,alpha,e,z,b,d,s,f;
        row>>mz>>mw>>mh>>mt>>mb>>mu>>alpha>>e>>z>>b>>d>>s>>f;
        if (mu!=mz) return 0;
        born_point(p,e,z);
        born=std::max(born,compare(p.amp2(),b,line));
        const auto v=p.virtual_result();
        for (int h:{-1,1}) for (int i:{-1,1}) for (int j:{-1,1}) {
            const auto tree=v.helicity({h,-h,i,j}).coefficient.tree;
            check(std::abs(tree-p.amp(h,-h,i,j))<1.e-13L,"Signed tree projection");
        }
        compare(v.double_pole/4,d,line,2.e-8L);
        compare(v.single_pole/4,s,line,2.e-8L);
        finite=std::max(finite,compare(v.finite/4,f,line,2.e-8L));
        return 1;
    });
    std::cout<<"Nine MadLoop virtual interferences, largest finite relative difference "<<finite<<'\n';
    radiation(p,common+"real.csv");

    auto f=hepcat::sm_loop::sew_massive_pair(sm,"e","t");
    hepcat::sm_loop::charged_pair_options opt;
    opt.order=8;
    auto k=hepcat::sm_loop::integrate_charged_pair(f,sm,250000,pair_project::inputs(),opt);
    auto r=p.integrate(250000,8);
    compare(r.interference.finite,k.interference.finite,"Integrated interference",2.e-9L);
    compare(r.inclusive,k.inclusive,"Inclusive hard coefficient",1.e-10L);
#else
    pair_project::pair p;
    check(p.beam_mass()>0,"The electron mass was dropped");
    events(common+"physical_born.csv",9,[&](auto& row,const auto& line) {
        R e,z,b;
        row>>e>>z>>b;
        born_point(p,e,z);
        born=std::max(born,compare(p.amp2(),b,line));
        return 1;
    });
    radiation(p,common+"physical_real.csv");
#ifdef PAIR_PHOTONIC
    physical_loop(argv[1],argv[2]);
#endif

    // A 53-bit cosine rounds to +/-1 at these angles. Check the
    // momentum interface against a calculation retaining the sine.
    const R e=500,s=e*e,eg=40,x=eg*e,pt=std::sqrt(s/4-x/2-p.mass()*p.mass());
    const R a3[]={(e-eg)/2,pt,0,-eg/2},a4[]={(e-eg)/2,-pt,0,-eg/2},k[]={eg,0,0,eg};
    const R b=std::sqrt(s/4-p.beam_mass()*p.beam_mass());
    for (int sign:{-1,1}) {
        const R sine=2.e-9L,z=sign*std::sqrt(1-sine*sine);
        const R a1[]={e/2,b*sine,0,b*z},a2[]={e/2,-b*sine,0,-b*z};
        compare(p.real_amp2(a1,a2,a3,a4,k),p.radiation_at_angle(s,x,x,z,sine,0).total,
                "Massive collinear limit",1.e-8L);
    }
#endif
    std::cout<<"Nine MadGraph Born points, largest relative difference "<<born<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
