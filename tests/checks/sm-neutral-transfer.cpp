// With no reference directory, exercise physical CP, IR and scale relations.
// Pass a directory with reference.csv, helicity.csv and averaged.csv for
// the full independent two-energy and two-scale comparison.
#include "sm_neutral_pair.hpp"
#include "sm_quark_pair.hpp"
#include "sm_semileptonic_inputs.hpp"
#include "model.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using values=std::array<R,5>;
using key=std::tuple<std::string,std::string,R,R,R,int,int,int,int>;
using grid=std::map<key,values>;
void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
grid read(const std::string& path,bool average) {
    std::ifstream f(path);
    std::string line;
    std::getline(f,line);
    require(line=="beam,field,energy,cosine,mu,"+std::string(average?"":"h1,h2,h3,h4,")+
            "born,ir_re,ir_im,re,im","Wrong or missing grid "+path);
    grid g;
    while(std::getline(f,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string n,q;
        R e,z,mu;
        int a=0,b=0,c=0,d=0;
        require(bool(row>>n>>q>>e>>z>>mu) && std::isfinite(e+z+mu),"Invalid coordinates");
        if (!average) require(bool(row>>a>>b>>c>>d),"Invalid spin labels");
        values x{};
        for (auto& r:x) require(bool(row>>r) && std::isfinite(r),"Invalid reference");
        row>>std::ws;
        require(row.eof() && g.emplace(key{n,q,e,z,mu,a,b,c,d},x).second,"Repeated or invalid row");
    }
    return g;
}
values pack(R b,const ct_value& v) {
    return {b,v.ir.real(),v.ir.imag(),v.finite.real(),v.finite.imag()};
}
R difference(const values& x,const values& y,R scale) {
    require(scale>0 && std::isfinite(scale),"Nonpositive normalization");
    R worst=0;
    for (int i=0;i<5;++i) {
        require(std::isfinite(x[i]) && std::isfinite(y[i]),"Nonfinite value");
        worst=std::max(worst,std::abs(x[i]-y[i])/scale);
    }
    return worst;
}
std::string partner(const model& sm,const std::string& beam) {
    const auto& p=sm.particle(beam);
    const auto& q=pair_detail::charged::charged_partner(sm,p).partner;
    return beam==p.name?q.name:q.antiname;
}

void weak_grids(const model& sm,const std::string& root) {
    auto fixed=read(root+"helicity.csv",false);
    auto amplitudes=read(root+"reference.csv",false);
    const auto rates=read(root+"averaged.csv",true);
    require(!rates.empty(),"No weak transfer data");
    std::cout<<"process\tstatus\tmax_scaled_error\tfixed_spin_count\taverage_count\tsigned_count\n";
    const auto in=model_ew_inputs(sm);
    for (auto it=rates.begin();it!=rates.end();) {
        const std::string n=std::get<0>(it->first),f=std::get<1>(it->first);
        const auto u=partner(sm,n),v=partner(sm,f);
        const auto p=quark_pair(sm,n,f,in,quark_channel::weak_transfer);
        std::set<int> points;
        unsigned count=0;
        R worst=0;
        while (it!=rates.end() && std::get<0>(it->first)==n && std::get<1>(it->first)==f) {
            const auto& [k,avg]=*it++;
            auto [x,y,e,z,mu,a,b,c,d]=k;
            const int choice=mu>1.5L*in.mz;
            require(std::abs(mu-(1+choice)*in.mz)<1e-9L &&
                    ((e==500 && z==.4L) || (e==800 && z==-.27L)) &&
                    points.insert(choice+2*(e==800)).second,"Unexpected weak sample");
            const auto result=p.evaluate(e*e,z,mu);
            const auto& av=result.average;
            worst=std::max(worst,difference(pack(av.tree(),av.correction()),avg,avg[0]));
            auto allowed=[&](const std::string& id,int h) {
                const auto& field=sm.particle(id);
                return field.mass!="0" || h==(id==field.name?-1:1);
            };
            for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-1,1}) for (int r:{-1,1}) {
                const std::array<int,4> spin{i,j,l,r};
                const auto h=result.helicity(spin);
                const auto t=h.electroweak.singlet;
                const auto amp=h.ew.singlet+h.mixed.singlet;
                require(std::abs(amp.uv)<1e-9L*std::sqrt(avg[0]),"Weak UV pole");
                if (!allowed(n,i)||!allowed(f,j)||!allowed(u,l)||!allowed(v,r)) {
                    require(t==0 && amp.ir==ct_value::number{} && amp.finite==ct_value::number{},
                            "Nonzero wrong-handed neutrino");
                    continue;
                }
                const key line{n,f,e,z,mu,i,j,l,r};
                const auto sums=result.summed(spin);
                worst=std::max(worst,difference(pack(t,amp),amplitudes.at(line),std::sqrt(avg[0])));
                worst=std::max(worst,difference(pack(sums.tree(),sums.correction()),fixed.at(line),avg[0]));
                amplitudes.erase(line);
                fixed.erase(line);
                ++count;
            }
            require(worst<1e-8L,"Weak comparison "+n+" "+f+" residual / 1e-8 = "+
                    std::to_string(double(worst*1e8L)));
        }
        require(points.size()==4 && count==(sm.particle(f).color==3?32:16),"Missing weak test");
        std::cout<<n<<" "<<f<<" -> "<<u<<" "<<v<<"\tcompared\t"<<std::setprecision(16)
                 <<worst<<"\t"<<count<<"\t4\t"<<count<<std::endl;
    }
    require(fixed.empty() && amplitudes.empty(),"Unconsumed weak transfer evidence");
}

void controls(const model& sm) {
    const auto in=model_ew_inputs(sm);
    for (std::string b:{"m","b","T"}) {
        const quark_pair p(sm,"ne",b,in,quark_channel::weak_transfer);
        const quark_pair cp(sm,"Ne",sm.antiparticle(b),in,quark_channel::weak_transfer);
        auto x=p.evaluate(250000,.4L).average,y=cp.evaluate(250000,.4L).average;
        require(difference(pack(x.tree(),x.correction()),pack(y.tree(),y.correction()),x.tree())<1e-8L,
                "Weak transfer CP mismatch "+b);
    }
    for (std::string f:{"M","m","u","T","l","L","e","E"}) {
        const neutral_transfer p(sm,"ne",f,in),cp(sm,"Ne",sm.antiparticle(f),in);
        auto higher=in;
        higher.scale*=2;
        const neutral_transfer q(sm,"ne",f,higher);
        for (R z:{-.7L,.4L}) {
            auto a=p.evaluate(250000,z),b=cp.evaluate(250000,z),c=q.evaluate(250000,z);
            for (auto part:{&neutral_transfer_result::ew,&neutral_transfer_result::strong}) {
                require(difference(pack(a.born,a.*part),pack(b.born,b.*part),a.born)<1e-8L,
                        "CP disagreement "+f);
                auto shifted=a.*part;
                shifted.finite+=std::log(4.L)*shifted.ir;
                require(difference(pack(a.born,shifted),pack(c.born,c.*part),a.born)<1e-8L,
                        "Scale disagreement "+f);
            }
        }
    }
    // Distinct, massive lines. Check CP and the complete average even
    // when the two masses are far apart.
    for (std::string f:{"M","t","e"}) {
        const neutral_transfer p(sm,"e",f,in),cp(sm,"E",sm.antiparticle(f),in);
        auto a=p.evaluate(250000,.4L),b=cp.evaluate(250000,.4L);
        if (f=="e") {
            auto exchanged=p.evaluate(250000,-.4L);
            require(difference(pack(a.born,a.ew),pack(exchanged.born,exchanged.ew),a.born)<1e-8L,
                    "Identical lepton rate changes upon exchanging final particles");
        }
        require(a.amplitudes.size()==16 && b.amplitudes.size()==16,"Wrong massive spin count");
        for (auto part:{&neutral_transfer_result::ew,&neutral_transfer_result::strong})
            require(difference(pack(a.born,a.*part),pack(b.born,b.*part),a.born)<1e-8L,
                    "Massive CP disagreement "+f);
    }
    bool refused=false;
    try {neutral_transfer p(sm,"ne","nm",in);}
    catch(const std::invalid_argument&) {refused=true;}
    require(refused,"Massless charged partner was accepted");
    refused=false;
    try {neutral_transfer p(sm,"e","E",in);}
    catch(const std::invalid_argument&) {refused=true;}
    require(refused,"Incomplete Bhabha scattering without annihilation");
}
}

int main(int argc,char** argv) try {
    require(argc==2 || argc==3 || (argc==4 && std::string(argv[3])=="weak"),
            "Usage: test_sm_neutral_transfer models [grids [weak]]");
    const model sm(argv[1],1,"SM",4);
    if (argc==2) {
        controls(sm);
        std::cout<<"Neutral transfer controls passed\n";
        return 0;
    }
    const std::string root=std::string(argv[2])+"/";
    if (argc==4) {weak_grids(sm,root);return 0;}
    auto fixed=read(root+"helicity.csv",false);
    auto signed_grid=read(root+"reference.csv",false);
    require(signed_grid.size()==fixed.size(),
            "Expected an independent signed amplitude for every helicity. "
            "Regenerate reference.csv for both beam charges with signed.py");
    const auto rates=read(root+"averaged.csv",true);
    std::map<std::pair<std::string,std::string>,std::pair<std::set<int>,R>> cases;
    // Lexicographic order keeps a single beam pair live. Reuse its
    // two scale-specific kernels across the angles and energies.
    std::pair<std::string,std::string> previous;
    std::array<std::unique_ptr<neutral_transfer>,2> kernels;
    for (const auto& [k,avg]:rates) {
        auto [n,f,e,z,mu,a,b,c,d]=k;
        auto& [samples,worst]=cases[{n,f}];
        auto in=model_ew_inputs(sm);
        const int h=sm.particle(n).name==n?-1:1;
        const int choice=mu>1.5L*in.mz;
        require(std::abs(mu-(1+choice)*in.mz)<1e-9L &&
                ((e==500 && z==.4L) || (e==800 && z==-.27L)) &&
                samples.insert(choice+2*(e==800)).second,"Unexpected sample");
        in.scale=mu;
        if (previous!=std::make_pair(n,f)) {
            kernels={};
            previous={n,f};
        }
        auto& kernel=kernels.at(choice);
        if (!kernel) kernel=std::make_unique<neutral_transfer>(sm,n,f,in);
        const auto x=kernel->evaluate(e*e,z);
        worst=std::max(worst,difference(pack(x.born,x.ew+x.strong),avg,avg[0]));
        const bool charged=sm.particle(n).mass!="0";
        for (int l:{-1,1}) for (int i:{-1,1}) for (int r:{-1,1}) for (int j:{-1,1}) {
            if (!charged && (l!=h || r!=h)) continue;
            const auto index=charged?8*(l>0)+4*(i>0)+2*(r>0)+(j>0):2*(i>0)+(j>0);
            const auto& spin=x.amplitudes.at(index);
            const auto v=spin.ew+spin.strong;
            const key line{n,f,e,z,mu,l,i,r,j};
            const auto sq=pack(spin.born*spin.born,(2*spin.born)*v);
            worst=std::max(worst,difference(sq,fixed.at(line),avg[0]));
            fixed.erase(line);
            worst=std::max(worst,difference(pack(spin.born,v),signed_grid.at(line),std::sqrt(avg[0])));
            signed_grid.erase(line);
        }
        require(worst<1e-8L,"Failed grid "+n+" "+f+" at "+std::to_string(double(e))+
                " GeV, discrepancy / 1e-8 = "+std::to_string(double(worst*1e8L)));
    }
    require(!cases.empty() && fixed.empty() && signed_grid.empty(),"Incomplete spin comparison");
    std::cout<<"process\tstatus\tmax_scaled_error\tfixed_spin_count\taverage_count\tsigned_count\n";
    for (const auto& [legs,outcome]:cases) {
        const auto& [n,f]=legs;
        require(outcome.first.size()==4,"Missing angle or scale");
        std::cout<<n<<" "<<f<<" -> "<<n<<" "<<f<<"\tcompared\t"<<std::setprecision(16)
                 <<outcome.second<<(sm.particle(n).mass=="0"?"\t16\t4\t":"\t64\t4\t")
                 <<(sm.particle(n).mass!="0"?64:16)<<"\n";
    }
} catch(const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
