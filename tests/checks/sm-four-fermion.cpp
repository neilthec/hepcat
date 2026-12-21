// CTest supplies models/ and the standalone MadLoop comparison directory.
#include "sm_four_fermion.hpp"
#include "model.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

using namespace hepcat;
using namespace sm_loop;

namespace {
using R=long double;
using values=std::array<R,4>;
struct stats {
    int count=0,nonzero=0;
    std::array<R,4> relative{},absolute{};
    void compare(const values& x,const values& y,const std::string& label) {
        ++count;
        if (y[0]!=0) ++nonzero;
        for (unsigned i=0;i<4;++i) {
            const R err=std::abs(x[i]-y[i]);
            absolute[i]=std::max(absolute[i],err);
            // UV-finite neutral channels retain roundoff in their
            // vanishing infrared coefficients in the reference.
            if (std::abs(y[i])>1.e-15L)
                relative[i]=std::max(relative[i],err/std::abs(y[i]));
            if (!std::isfinite(err) || err>2.e-8L*std::abs(y[i])+2.e-14L) {
                std::cerr<<std::setprecision(15)<<label<<", coefficient "<<i<<" got "
                         <<x[i]<<" expected "<<y[i]<<'\n';
                throw std::runtime_error("MadLoop discrepancy");
            }
        }
    }
    void print(const std::string& label) const {
        std::cout<<count<<" "<<label<<" ("<<nonzero<<" with a nonzero Born term)\n";
        for (const auto& x:{relative,absolute}) {
            for (auto v:x) std::cout<<std::setw(15)<<v;
            std::cout<<'\n';
        }
    }
};
template<class T> values extract(const T& x,R weight=1) {
    return {weight*x.born,weight*x.double_pole,weight*x.single_pole,weight*x.finite};
}
void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
using key=std::pair<std::string,std::array<R,8>>;
struct study {
    stats summed,spins;
    R worst_uv=0;
    void scan(const model& sm,const std::string& where,const std::string& prefix,int expected) {
        std::map<std::string,four_fermion_formula> formulas;
        std::map<key,four_fermion_result> points;
        std::set<std::pair<key,std::array<int,4>>> labels;
        for (bool polarized:{false,true}) {
            const std::string path=where+"/"+prefix+(polarized?"helicity.csv":"virtual.csv");
            std::ifstream input(path);
            std::string line;
            require(bool(std::getline(input,line)),"Missing input "+path);
            while (std::getline(input,line)) {
                std::replace(line.begin(),line.end(),',',' ');
                std::istringstream row(line);
                key k;
                auto& name=k.first;
                row>>name;
                auto& a=k.second;
                for (auto& x:a) row>>x;
                std::array<int,4> h{};
                if (polarized) for (auto& spin:h) row>>spin;
                values ref{};
                for (auto& x:ref) row>>x;
                require(bool(row) && (row>>std::ws).eof(),"Bad reference row "+line);
                const bool crossed=name=="cross";
                if (polarized) {
                    require(labels.emplace(k,h).second,"Duplicate helicities "+line);
                    const auto& x=points.at(k);
                    spins.compare(extract(x.helicity(h,crossed)),ref,prefix+" "+line);
                    continue;
                }
                if (!formulas.count(name)) {
                    const auto first=prefix=="charged-"?"e":"ne";
                    if (prefix=="current-") {
                        require(name=="m" || name=="u","Unknown charged pair");
                        formulas.emplace(name,sew_four_fermion(sm,{"ne","e",name=="m"?"nm":"u",name=="m"?"m":"d"}));
                    } else formulas.emplace(name,sew_four_fermion(sm,first,crossed?"nm":name));
                }
                ew_inputs in;
                in.mz=a[0]; in.mw=a[1]; in.mh=a[2]; in.masses.fill(0);
                in.masses[0]=a[3]; in.scale=a[4]; in.alpha=a[5];
                const R s=a[6]*a[6],t=-s*(1-a[7])/2;
                const auto x=evaluate_four_fermion(formulas.at(name),sm,crossed?t:s,crossed?-s-t:t,in);
                require(points.emplace(k,x).second,"Duplicate point "+line);
                summed.compare(extract(x,.25L),ref,prefix+" "+line);
                for (const auto& channel:x.channels) {
                    const auto uv=s*std::abs(channel.coefficient.uv);
                    require(uv<1.e-10L,"Residual UV pole at "+line);
                    worst_uv=std::max(worst_uv,uv);
                }
            }
        }
        require(int(points.size())==expected && labels.size()==16*points.size(),
                "Missing comparisons for "+prefix);
    }
};

void rates(const model& sm,const std::string& root) {
    std::ifstream input(root+"/rates.csv");
    std::string line;
    require(bool(std::getline(input,line)),"Missing integrated MadLoop data");
    R peak_virtual=0,peak_rate=0,peak_pole=0,peak_scale=0;
    std::set<std::pair<std::string,unsigned>> keys;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string name;
        R energy,mu,born,dbl,single,finite,real,inclusive;
        unsigned order;
        row>>name>>energy>>mu>>order>>born>>dbl>>single>>finite>>real>>inclusive;
        require(bool(row) && (row>>std::ws).eof() && keys.emplace(name,order).second,
                "Invalid or repeated rate "+line);
        ew_inputs in;
        in.masses.fill(0); in.masses[0]=173; in.mw=80.419L; in.scale=mu;
        const auto f=sew_four_fermion(sm,"ne",name);
        const auto x=integrate_four_fermion(f,sm,energy*energy,in,order);
        auto error=[&](R a,R b){return std::abs(a-b)/born;};
        require(born>0 && x.born_error<1.e-11L*born && error(x.born,born)<1.e-11L,"Total Born");
        const R pole=std::max(error(x.virt.double_pole,-x.real.double_pole),
                              error(x.virt.single_pole,-x.real.single_pole));
        peak_pole=std::max(peak_pole,pole);
        require(pole<1.e-11L && error(x.virt.double_pole,dbl)<1.e-11L &&
                error(x.virt.single_pole,single)<1.e-11L,"Integrated pole discrepancy");
        const R v=std::abs(x.virt.finite/finite-1);
        const R r=std::abs(x.inclusive/inclusive-1);
        require(v<1.e-8L && r<1.e-9L && error(x.real.finite,real)<1.e-11L,
                "Integrated finite discrepancy "+line);
        peak_virtual=std::max(peak_virtual,v);
        peak_rate=std::max(peak_rate,r);
        if (order==24) {
            in.scale*=2;
            const auto y=integrate_four_fermion(f,sm,energy*energy,in,order);
            const auto shift=error(x.inclusive,y.inclusive);
            require(shift<1.e-10L,"Inclusive scale dependence "+line);
            peak_scale=std::max(peak_scale,shift);
        }
    }
    require(keys.size()==10,"Expected two independent orders in five channels");
    std::cout<<"Integrated relative errors, virtual "<<peak_virtual<<", inclusive "<<peak_rate
             <<". Net pole and scale change / Born "<<peak_pole<<" "<<peak_scale<<'\n';
}

void guards(const model& sm) {
    const auto z=sew_four_fermion(sm,"ne","m");
    ew_inputs in;
    in.masses.fill(0); in.masses[0]=173;
    const auto& ch=z.channels.at(0);
    require(ch.boxes.mathematica().find("LoopMixedD[")!=std::string::npos &&
            ch.vertices.mathematica().find("LoopC00[")!=std::string::npos,
            "Missing regular metric moments in symbolic output");
    // Keep the full physical domain check. A nearly collinear point
    // with an almost zero Gram determinant still has a finite value.
    for (const R t:{-1.e-7L,-40000.L+1.e-7L}) {
        const auto x=evaluate_four_fermion(z,sm,40000,t,in);
        require(std::isfinite(x.finite),"Nonfinite near-collinear amplitude");
    }
    auto reject=[](auto f) {
        try {f();} catch(const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid exchange inputs accepted");
    };
    reject([&]{evaluate_four_fermion(z,sm,40000,0,in);});
    reject([&]{evaluate_four_fermion(z,sm,40000,50,in);});
    reject([&]{evaluate_four_fermion(z,sm,in.mz*in.mz,-3200,in);});
    reject([&]{evaluate_four_fermion(sew_four_fermion(sm,"ne","e"),sm,-3200,in.mw*in.mw,in);});
    reject([&]{sew_four_fermion(sm,"b","u");});
    reject([&]{sew_four_fermion(sm,{"ne","e","m","nm"});});
    reject([&]{sew_four_fermion(sm,{"ne","m","u","d"});});
    reject([&]{sew_final_photon(sew_four_fermion(sm,"ne","e"),sm);});
    reject([&]{sew_final_photon(sew_four_fermion(sm,"e","m"),sm);});
    reject([&]{sew_final_photon(sew_four_fermion(sm,"ne","ne"),sm);});
    reject([&]{sew_final_photon(sew_four_fermion(sm,{"ne","e","u","d"}),sm);});
    in.masses[7]=.105L;
    reject([&]{evaluate_four_fermion(z,sm,40000,-14000,in);});
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Supply models and ew-four-madloop");
    const model sm(argv[1],1,"SM",4);
    study report;
    for (auto [prefix,size]:std::map<std::string,int>{{"",50},{"extra-",30},
                                                      {"charged-",70},{"current-",20}}) {
        report.scan(sm,argv[2],prefix,size);
        std::cout<<"Checked "<<size<<" "<<prefix<<"virtual points"<<std::endl;
    }
    std::cout<<"Peak relative and absolute differences in Born, double, single and finite\n";
    report.summed.print("four-state averages");
    report.spins.print("fixed helicities");
    std::cout<<"Largest |s_CM UV| "<<report.worst_uv<<std::endl;
    require(report.spins.nonzero==410,"Nonzero helicity count changed");
    guards(sm);
    rates(sm,argv[2]);
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
