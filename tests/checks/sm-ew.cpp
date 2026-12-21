// Cross-check constructive two-point products. All changes of convention
// are confined to this executable. The library never reads a reference file.
#include "sm_ew.hpp"
#include "model.hpp"
#include "sm_vacuum.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using T=ew_term;
using Ch=ew_channel;
using Sec=ew_sector;
using path=std::filesystem::path;
const R pi=std::acos(-1.L);
const std::map<std::string,Ch> channels{
    {"AA",Ch::aa},{"AZ",Ch::az},{"ZZ",Ch::zz},{"WW",Ch::ww},{"HH",Ch::hh}};

void require(bool test,const std::string& msg) {
    if (!test) throw std::runtime_error(msg);
}
struct comparison {
    R worst=0;
    int count=0;
    void check(std::string label,R got,R want,R floor=1) {
        R err=std::abs(got-want)/std::max(floor,std::abs(want));
        if (!(err<2e-10L)) {
            std::cerr<<std::setprecision(17)<<label<<" got "<<got<<" expected "<<want<<"\n";
            throw std::runtime_error("EW comparison failed");
        }
        ++count;
        worst=std::max(err,worst);
    }
    void term(std::string label,T got,T want,R floor=1) {
        check(label+" UV",got.uv,want.uv,floor);
        check(label+" IR",got.ir,want.ir,floor);
        check(label+" finite",got.finite.real(),want.finite.real(),floor);
        check(label+" cut",got.finite.imag(),want.finite.imag(),floor);
    }
    void report(const std::string& label) const {
        std::cout<<label<<"   "<<count<<" components   max scaled error "<<worst<<"\n";
    }
};
T add(T a,R c,T b) {return {a.uv+c*b.uv,a.ir+c*b.ir,a.finite+c*b.finite};}
T scale(T a,R c) {return add({},c,a);}
T real(T a) {return {a.uv,a.ir,a.finite.real()};}
struct table {
    std::ifstream file;
    std::istringstream cells;
    explicit table(const path& file_name):file(file_name) {
        require(next(),"Missing table "+file_name.string());
    }
    bool next() {
        std::string line;
        if (!std::getline(file,line)) return false;
        std::replace(line.begin(),line.end(),',',' ');
        cells.clear(); cells.str(line);
        return true;
    }
    std::string key() {
        std::string s; require(bool(cells>>s),"Missing column"); return s;
    }
    R number() {return std::stold(key());}
    T read(bool imag=false) {
        T a{number(),number(),number()};
        if (imag) a.finite.imag(number());
        return a;
    }
};

void reference(const electroweak& ew,const path& dir) {
    comparison c;
    auto p=ew.inputs();
    int rows=0;
    for (auto name:{"unitary.csv","unitary-timelike.csv"}) {
        table data(dir/"ew-reference"/name);
        while (data.next()) {
            auto label=data.key();
            auto ch=channels.at(label);
            R s=data.number();
            // Use the exact machine pole to select the regulated W slope.
            if (ch==Ch::ww && std::abs(s-p.mw*p.mw)<1e-9L) s=p.mw*p.mw;
            auto t=ew.self_energy(ch,s,Sec::bosons);
            c.term(label,t.transverse.value,data.read(true));
            c.term(label+" slope",t.transverse.slope,data.read(true),.001L);
            if (ch==Ch::aa || ch==Ch::az) {
                c.term(label+" parallel",t.parallel.value,{});
                c.term(label+" parallel slope",t.parallel.slope,{});
            }
            ++rows;
        }
    }
    require(rows==19,"Incomplete independent diagram comparison");
    c.report("Boson products vs 19 independent diagram values and slopes");
}

void poles(const hepcat::model& sm,ew_inputs p) {
    electroweak ew(sm,p);
    const R w=p.mw*p.mw,z=p.mz*p.mz,h=p.mh*p.mh;
    comparison c;
    for (auto part:{Sec::bosons,Sec::fermions,Sec::full}) {
        for (auto [name,ch]:channels) {
            const R m=ch==Ch::hh?h:ch==Ch::ww?w:ch==Ch::aa?0:z;
            auto f=ew.renormalized(ch,m,part);
            c.term(name+" pole",real(f.value),{});
            if (ch!=Ch::az) c.term(name+" residue",real(f.slope),{});
            else c.term("mixing",real(ew.renormalized(ch,0,part).value),{});
            if (ch!=Ch::hh) {
                auto a=ew.self_energy(ch,0,part);
                c.term(name+" no kinematic pole",a.parallel.value,a.transverse.value);
                auto difference=[](T t,T u,R x){
                    return T{t.uv-x*u.uv,t.ir-x*u.ir,t.finite-x*u.finite};
                };
                const auto at_zero=ew.vector_coefficients(ch,0,part);
                c.term(name+" zero-transfer moment",at_zero.dyad,
                       difference(a.transverse.slope,a.parallel.slope,1));
                for (R x:{-2*w,3*z}) {
                    const auto v=ew.vector_coefficients(ch,x,part);
                    const auto ordinary=ew.self_energy(ch,x,part);
                    c.term(name+" transverse",v.transverse,ordinary.transverse.value);
                    c.term(name+" dyad",difference(v.transverse,v.dyad,x),ordinary.parallel.value);
                }
            }
        }
    }
    const auto threshold=ew.vector_coefficients(Ch::aa,4*w,Sec::bosons);
    c.term("Photon insertion at the charged vector threshold",threshold.transverse,
           {4*w*threshold.dyad.uv,4*w*threshold.dyad.ir,4*w*threshold.dyad.finite});
    const auto b=ew.on_shell(Sec::bosons);
    const R f=p.alpha/(4*pi);
    c.check("W soft pole",b.ww.ir,-2*f);
    c.check("charge pole",b.charge.uv,-3.5L*f);
    c.check("weak pole",b.weak.uv,-43*f/(12*(1-w/z)));
    c.check("hypercharge pole",b.isospin_y.uv,f*z/(12*w));
    // Check the explicit spin-product calculation in the text, including
    // the rational constant from the regulated spin trace. The two higher
    // powers survive the zero-momentum subtraction on an isolated link.
    c.check("photon slope at zero", -b.aa.finite.real(),
            f*(-7*std::log(p.scale*p.scale/w)-2.L/3),.001L);
    for (const R s:{-z,z,7*w}) {
        const auto photon=ew.renormalized(Ch::aa,s,Sec::bosons);
        c.check("photon polynomial after subtraction",photon.value.uv,
                f*s*s/w*(7.L/6+s/(12*w)));
    }
    const auto d=ew.on_shell();
    c.check("full charge pole",d.charge.uv,11*f/6);
    c.check("full weak pole",d.weak.uv,-19*f/(12*(1-w/z)));
    c.check("full hypercharge pole",d.isospin_y.uv,41*f*z/(12*w));
    // SM one-loop running, in the convention Mh^2=2 lambda v^2.
    const R g2=4*pi*p.alpha/(1-w/z),gp2=4*pi*p.alpha*z/w;
    const R v2=4*w/g2,lambda=h/(2*v2);
    R beta=24*lambda*lambda-(9*g2+3*gp2)*lambda
          +3*(2*g2*g2+(g2+gp2)*(g2+gp2))/8;
    c.check("bosonic quartic pole",b.quartic.uv,beta/(32*pi*pi*lambda));
    for (int i=0;i<9;++i) {
        const R yukawa2=2*p.masses[i]*p.masses[i]/v2;
        beta+=(i<6?3:1)*yukawa2*(4*lambda-2*yukawa2);
    }
    c.check("quartic pole",d.quartic.uv,beta/(32*pi*pi*lambda));
    // At the charged threshold the pole limit and epsilon expansion do
    // not commute. A neighboring point must not acquire a discrete IR pole.
    for (R s:{std::nextafter(w,0.L),std::nextafter(w,2*w)}) {
        const auto q=ew.self_energy(Ch::ww,s,Sec::bosons).transverse.slope;
        require(q.ir==0 && std::isfinite(q.finite.real()) && std::isfinite(q.finite.imag()),
                "Ill-defined charged threshold neighbor");
    }
    c.report("Pole, mixing and charge checks");
}

void fermion_check(const hepcat::model& sm) {
    comparison c;
    ew_inputs p;
    electroweak ew(sm,p);
    const vacuum_parameters in{p.scale,p.alpha,0,p.mz,p.mw};
    const std::string names[]={"t","b","c","s","u","d","e","m","l","ne","nm","nl"};
    for (R s:{-13000.L,1370.L,160000.L}) {
        auto m=[&](int i){return i<9?p.masses[i]:0.L;};
        for (auto ch:{Ch::ww,Ch::zz}) {
            T trans{},along{};
            for (int i=0;i<(ch==Ch::zz?12:6);++i) {
                const int d=i<3?2*i+1:i+3, u=i<3?2*i:i+6;
                auto f=ch==Ch::zz ? fermion_zz(sm,names[i],m(i),s,in)
                                   : fermion_ww(sm,names[d],names[u],m(d),m(u),s,in);
                trans=add(trans,1,{f.transverse.pole,0,f.transverse.finite});
                along=add(along,-1,{f.longitudinal.pole,0,f.longitudinal.finite});
            }
            auto a=ew.self_energy(ch,s,Sec::fermions);
            c.term("fermion transverse",a.transverse.value,trans);
            c.term("fermion parallel",a.parallel.value,along);
        }
    }
    p.masses={173};
    const R a=173*173, v2=4*p.mw*p.mw*(1-p.mw*p.mw/(p.mz*p.mz))/(4*pi*p.alpha);
    const R f=6*a/(v2*16*pi*pi);
    const auto q=electroweak(sm,p).self_energy(Ch::hh,4*a,Sec::fermions);
    c.term("Higgs threshold",q.transverse.slope,{f,0,f*(2+std::log(p.scale*p.scale/a))});
    c.report("Fermion products vs quadrature and the scalar threshold limit");
}

void madloop(const hepcat::model& sm,const path& dir,int mh) {
    ew_inputs p; p.mw=80.419L; p.mh=mh; p.masses={173};
    const auto d=electroweak(sm,p).on_shell();
    const R w=p.mw*p.mw,z=p.mz*p.mz,h=p.mh*p.mh;
    const R sw=std::sqrt(1-w/z),v=2*sw*p.mw/std::sqrt(4*pi*p.alpha);
    // Canceled one-point contributions in the two conventions.
    const R k=p.alpha/(16*pi*sw*sw*w);
    const T delta{k*(2*w+z),0,k*(2*w*(1+std::log(z/w))+z)};
    std::map<std::string,T> expected{
        {"HIGGSTADPOLE",add(d.tadpole,-v*h/2,delta)},
        {"HMASS2",add(d.mh2,1.5L*h,delta)},
        {"WMASS2",add(d.mw2,w,delta)}, {"ZMASS2",add(d.mz2,z,delta)},
        {"SWCOUP",scale(d.sine,sw)}, {"ECOUP",d.charge}};
    // Gauge-dependent fields require their own independently calculated
    // differences. Do not use these as evidence for gauge independence.
    std::map<std::string,T> fields{{"HH",d.hh},{"WW",d.ww},{"ZZ",d.zz},
                                   {"AA",d.aa},{"AZ",d.az},{"ZA",d.za}};
    table delta_fields(dir/"ew-reference"/"fields.csv");
    while (delta_fields.next()) {
        if (delta_fields.number()!=mh) continue;
        const auto name=delta_fields.key();
        const auto value=add(fields.at(name),1,delta_fields.read());
        const bool mixed=name=="AZ" || name=="ZA";
        expected.emplace((name=="HH" || name=="WW" ? name.substr(0,1):name)+"WCFT",scale(value,mixed?-1:1));
    }
    std::cout<<"MH "<<mh<<" GeV   charge "<<d.charge.finite.real()
             <<"   delta sw "<<sw*d.sine.finite.real()
             <<"   W mass^2 "<<d.mw2.finite.real()
             <<"   W conversion "<<w*delta.finite.real()<<"\n";
    table data(dir/"ew-madloop"/(mh==125?"ew-madloop.csv":"ew-madloop-mh140.csv"));
    comparison c;
    require(expected.size()==12,"Missing field shifts");
    while (data.next()) {
        const auto key=data.key();
        const auto b=data.read();
        const auto a=expected.at(key);
        for (auto [x,y]:{std::pair{a.uv,b.uv},std::pair{a.ir,b.ir},
                         std::pair{a.finite.real(),b.finite.real()}})
            c.check(key,x,y,1.e-5L);
        expected.erase(key);
    }
    require(expected.empty(),"Incomplete MadLoop reference");
    c.report("MadLoop 12 counterterms in matching conventions");
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Expected models and checks directories");
    hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(10);
    // The precision reference was generated with the explicit benchmark
    // input set, not the current model file.
    reference(electroweak(sm,ew_inputs{}),argv[2]);
    poles(sm,{});
    fermion_check(sm);
    ew_inputs other;
    other.mw=78.5L;other.mz=92.5L;other.mh=195;other.scale=143;other.alpha=1/128.L;
    poles(sm,other);
    madloop(sm,argv[2],125);
    madloop(sm,argv[2],140);
    return 0;
} catch (const std::exception& error) {
    std::cerr<<error.what()<<"\n";
    return 1;
}
