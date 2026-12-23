// Check running inputs, the finite scalar counterterms and independent
// spin-averaged MadLoop interferences. All momenta use model 1 masses.
#include "sm_yukawa.hpp"
#include "sm_boson_pair_event.hpp"
#include "sm_loop_hosts/particle/inclusive.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using path=std::filesystem::path;
using moment_detail::prepared_tensor;

R running_error{},madloop_error{},derivative_error{};
const std::string flavors="udscbt";

void compare(R value,R expected,R norm,R tolerance,R& peak,const std::string& label) {
    const R error=std::abs(value-expected)/norm;
    if (!(norm>0 && std::isfinite(norm) && error<=tolerance)) {
        std::ostringstream out;
        out<<std::setprecision(16)<<label<<", got "<<value<<", expected "<<expected
           <<", scaled difference "<<error;
        throw std::runtime_error(out.str());
    }
    peak=std::max(peak,error);
}

// Check the evolution independently of the matrix elements. The fixture
// includes the top pole conversion and running across heavy thresholds.
void check_running(const model& sm,const path& file) {
    std::ifstream in(file);
    std::string line;
    if (!std::getline(in,line) || line!="scale_GeV\talpha_s\tu_GeV\td_GeV\ts_GeV\tc_GeV\tb_GeV\tt_GeV")
        throw std::runtime_error("Missing or malformed CRunDec table "+file.string());
    for (R scale:{250.L,500.L,1000.L}) {
        const auto y=running_yukawas::at(sm,scale);
        R mu,a;
        if (!(in>>mu>>a) || mu!=scale) throw std::runtime_error("Invalid CRunDec grid");
        compare(y.alpha_s,a,a,5.e-9L,running_error,"Running alpha_s");
        for (char f:flavors) {
            R m;
            if (!(in>>m)) throw std::runtime_error("Missing CRunDec mass");
            const auto& q=y.quarks.at(std::string(1,f));
            compare(q.ratio*q.kinetic,m,m,5.e-9L,running_error,std::string("Running mass for ")+f);
        }
    }
    if (in>>line) throw std::runtime_error("Extra CRunDec values");
}

struct reference {
    std::string pair,field;
    R energy,cosine,mu,mu_y,ratio,born,os,ms,ir,pole2;
};

// The matching term is a directional derivative of the coherent amplitude.
// Vary only the scalar vertices. For a tree of degree at most two, the
// symmetric difference cancels all quadratic terms exactly.
void check_derivative(const model& sm,const std::string& pair,const std::string& field,
                      const std::string& varied) {
    auto y=running_yukawas::at(sm,500);
    for (auto& [name,q]:y.quarks) if (name!=varied) q.delta=0;
    auto tree=[&](R step) {
        auto trial=y;
        auto& q=trial.quarks.at(varied);
        q.ratio*=1+step*q.delta;
        return prepared_tensor(sew_boson_pair_qcd(sm,pair,field,trial).tree);
    };
    constexpr R h=.01L;
    const auto plus=tree(h),minus=tree(-h);
    const prepared_tensor matched(sew_boson_pair_qcd(sm,pair,field,y).qcd);
    y.quarks.at(varied).delta=0;
    const prepared_tensor original(sew_boson_pair_qcd(sm,pair,field,y).qcd);
    const auto mode=boson_pair_detail::order(sm,pair,field);
    const auto in=model_ew_inputs(sm);
    R target=0,residual=0;
    boson_pair_detail::evaluate_event(sm,in,mode,boson_pair_detail::threshold(sm,in,mode),
        model_alpha_s(sm),500.L*500,-.4L,in.mz,
        [&](const auto&,auto,auto& event,const auto&,const auto& args) {
            auto amp=[&](const auto& tensor){return event.evaluate(tensor,{},args).finite;};
            const auto d=(amp(plus)-amp(minus))/(2*h);
            target+=std::norm(d);
            residual+=std::norm(amp(matched)-amp(original)-d);
        });
    compare(std::sqrt(residual),0,std::sqrt(target),2.e-8L,derivative_error,
            pair+" "+field+" derivative in "+varied);
}

void check_point(const model& sm,const reference& r,const running_yukawas& y,
                 const std::string& label) {
    const auto matched=sew_boson_pair_qcd(sm,r.pair,r.field,y);
    const prepared_tensor tree(matched.tree),ms(matched.qcd);
    auto os_inputs=y;
    os_inputs.quarks.at(r.field).delta=0;
    const prepared_tensor os(sew_boson_pair_qcd(sm,r.pair,r.field,os_inputs).qcd);
    const auto mode=boson_pair_detail::order(sm,r.pair,r.field);
    const auto in=model_ew_inputs(sm);
    R born=0,original=0,converted=0,ir=0,pole2=0;
    unsigned spins=0;
    boson_pair_detail::evaluate_event(sm,in,mode,boson_pair_detail::threshold(sm,in,mode),
        model_alpha_s(sm),r.energy*r.energy,r.cosine,r.mu,
        [&](const auto&,auto,auto& event,const auto&,const auto& args) {
            const auto b=event.evaluate(tree,{},args).finite;
            const auto v=event.evaluate_laurent(ms,{},args);
            const auto old=event.evaluate_laurent(os,{},args);
            const auto interference=[&](const auto& c){return 2*std::real(std::conj(b)*c);};
            const R norm=std::sqrt(r.born);
            if (!(std::abs(v.uv)+std::abs(old.uv)+std::abs(v.ir2)+std::abs(old.ir2)
                  +std::abs(v.ir-old.ir)<2.e-9L*norm))
                throw std::runtime_error("UV, double or changed soft pole in "+label);
            born+=std::norm(b);
            original+=interference(old.finite);
            converted+=interference(v.finite);
            ir+=interference(v.ir);
            pole2+=interference(v.ir2);
            ++spins;
        });
    // Two spin states per final fermion. Average only the incident spins.
    const R weight=4.L*sm.particle(r.field).color/spins;
    auto test=[&](R got,R expected,const char* name) {
        compare(weight*got,expected,r.born,2.e-8L,madloop_error,label+" "+name);
    };
    test(born,r.born,"Born");
    test(original,r.os,"OS");
    test(converted,r.ms,"MSbar");
    test(ir,r.ir,"single pole");
    test(pole2,r.pole2,"double pole");
}

void check_decays(const model& sm) {
    const auto in=model_ew_inputs(sm);
    const auto y=running_yukawas::at(sm,in.mh);
    const auto alpha=model_alpha_s(sm);
    const R pi=std::acos(-1.L);
    R error=0;
    for (const auto& [field,a]:y.quarks) {
        const auto m=a.kinetic;
        if (2*m>=in.mh) continue;
        const auto f=sew_decay_current(sm,"h",field,sm.antiparticle(field));
        const auto v=evaluate_decay_current(f,sm);
        const auto phase=std::sqrt(1-4*m*m/(in.mh*in.mh))/(16*pi*in.mh);
        const auto fixed=inclusive_decay_weight(sm,f,v,in.mh,m,m)*phase;
        const auto matched=inclusive_decay_weight(sm,f,v,in.mh,m,m,&y)*phase;
        const auto q=inclusive_pair(*f.qcd,sm,in.mh*in.mh);
        const auto ew=fixed-q.width;
        compare(matched,ew+a.ratio*a.ratio*(q.width+2*a.delta*q.born_width),
                q.born_width,1.e-9L,error,field+" inclusive width");
        const auto factor=(matched-ew)/(q.born_width*a.ratio*a.ratio);
        if (m/in.mh<1.e-4L) {
            const auto expected=1+17*alpha/(3*pi);
            if (std::abs(factor-expected)>2.e-7L)
                throw std::runtime_error("Missing light scalar inclusive limit for "+field);
        }
        for (int h:{-1,1}) {
            auto amps=sew_scalar_decay_qcd(sm,field,h,h,y);
            if (amps.tree.mathematica().empty() || amps.qcd.latex().empty())
                throw std::runtime_error("Incomplete scalar formula");
        }
        std::cout<<std::setprecision(12)<<field<<" decay OS "<<fixed<<" running "<<matched
                 <<" GeV, QCD / running Born "<<factor<<'\n';
    }
}

void check_madloop(const model& sm,const path& file) {
    std::ifstream in(file);
    std::string line;
    if (!std::getline(in,line) ||
        line!="process,field,energy,cosine,mu,mu_y,ratio,born,os_re,ms_re,ir_re,double_re")
        throw std::runtime_error("Missing or malformed MadLoop table "+file.string());
    std::set<std::tuple<std::string,std::string,R,int>> seen;
    const auto mu=model_ew_inputs(sm).mz;
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        reference r;
        std::string extra;
        if (!(row>>r.pair>>r.field>>r.energy>>r.cosine>>r.mu>>r.mu_y>>r.ratio
                >>r.born>>r.os>>r.ms>>r.ir>>r.pole2) || row>>extra ||
            (r.pair!="Ah" && r.pair!="hh") || r.field.size()!=1 ||
            flavors.find(r.field)==std::string::npos || r.mu_y!=500 || std::abs(r.mu-mu)>1.e-10L)
            throw std::runtime_error("Invalid MadLoop row "+line);
        auto y=running_yukawas::at(sm,r.mu_y);
        auto& q=y.quarks.at(r.field);
        const int sample=r.ratio==1?0:std::abs(r.ratio-.7L)<1.e-12L?1:2;
        if (sample==2) compare(q.ratio,r.ratio,r.ratio,5.e-9L,running_error,line);
        const R z=r.energy==500?-.4L:r.energy==800?.27L:
                  r.energy==(r.field=="t"?400:300)?.3L:2.L;
        if (z>1 || std::abs(r.cosine-z)>1.e-14L ||
            !seen.emplace(r.pair,r.field,r.energy,sample).second)
            throw std::runtime_error("Unexpected or repeated MadLoop point "+line);
        // Match the supplied Yukawa exactly after checking the independently
        // evolved input, keeping the loop comparison free of running error.
        q.ratio=r.ratio;
        check_point(sm,r,y,line);
    }
    if (seen.size()!=2*flavors.size()*3*3) throw std::runtime_error("Incomplete MadLoop sample");
    std::cout<<seen.size()<<" MadLoop points, maximum error in Born units "<<madloop_error<<'\n';
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Use models path/to/madloop.csv");
    const model sm(argv[1],1,"SM",4);
    const path csv(argv[2]);
    check_running(sm,csv.parent_path().parent_path()/"yukawa-inputs"/"crundec.tsv");
    check_decays(sm);
    for (auto pair:{"hh","Ah"}) for (auto field:{"u","t"})
        check_derivative(sm,pair,field,field);
    // The charged process contains a gauge term and both quark Yukawas.
    // Isolate them to detect a coupling evaluated on the wrong flavor.
    for (auto field:{"t","b"}) check_derivative(sm,"W+h","t",field);
    check_madloop(sm,csv);
    std::cout<<"Maximum relative running error "<<running_error
             <<", amplitude derivative error "<<derivative_error<<'\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
