#include "sm_gluon_lepton.hpp"
#include "higgs_triangle.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_gluon_cut.hpp"
#include "model.hpp"
#ifdef CHECK_GLUON_LEPTON
#include "gluon_lepton.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
static void require(bool ok,const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}
// Evaluate the symbolic simplex densities directly near the forward
// direction, independently of the closed-form spacelike moments.
static R simplex_sum(const hepcat::model& sm,const hepcat::amp_expression& formula,R t) {
    using namespace hepcat;
    Algebra a;
    const auto raw=validation_detail::import_expression(a,formula);
    validation::parameters values;
    for (auto [k,v]:symbolic::bindings(sm,model_ew_inputs(sm),model_alpha_s(sm))) values[k]=v;
    values["LoopT"]=t;
    std::function<Id(Id)> integrate=[&](Id id) {
        auto x=a.node(id);
        if (!x.compound || x.head=="ModelParameter") return id;
        if (x.head=="LoopX") return a.atom("coord"+a.format(x.args.at(0)));
        for (auto& y:x.args) y=integrate(y);
        if (x.head!="LoopSimplex") return a.call(x.head,x.args);
        const auto key="moment"+std::to_string(id);
        C sum=0;
        hepcat::sm_loop::detail::quadrature(10,[&](R u,R w) {
            values["coord1"]=u;
            hepcat::sm_loop::detail::quadrature(10,[&](R v,R r) {
                values["coord2"]=(1-u)*v;
                sum+=w*r*(1-u)*validation::evaluate_scalar(a,x.args.at(1),values);
            });
        });
        values[key]=sum;
        return a.atom(key);
    };
    const auto projected=integrate(raw);
    return validation::evaluate_scalar(a,projected,values).real();
}
int main(int argc,char** argv) {
    require(argc==3,"Supply models and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto inputs=model_ew_inputs(sm);
    const std::filesystem::path dir(argv[2]);
    std::map<std::pair<std::string,R>,gluon_lepton_result> cache;
    R signed_peak=0,spin_peak=0,avg_peak=0,null_peak=0;
    unsigned count[3]={};
    for (int test=0;test<3;++test) {
        std::ifstream file(dir/(test==0?"gluon-lepton-reference/reference.csv":
            test==1?"gluon-lepton-madloop/helicity.csv":"gluon-lepton-madloop/averaged.csv"));
        std::string line;
        require(bool(std::getline(file,line)),"Missing independent check");
        std::set<std::string> rows;
        while (std::getline(file,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            std::string f;
            R e,c,mu;
            row>>f>>e>>c>>mu;
            require(row && std::abs(mu-inputs.mz)<1e-10L && std::abs(c)<1,"Invalid test input");
            const auto key=std::make_pair(f,e);
            if (!cache.count(key)) {
                gluon_leptons calc(sm,f);
                auto a=calc.evaluate(e),b=calc.evaluate(e,144);
                require(std::abs(a.scalar-b.scalar)+std::abs(a.axial-b.axial)
                    <=2e-12L*(std::abs(a.scalar)+std::abs(a.axial)),"Unstable triangle");
                cache.emplace(key,a);
            }
            const auto& x=cache.at(key);
            std::string tag=f+" "+std::to_string(e);
#ifdef CHECK_GLUON_LEPTON
            const gluon_lepton_project::point sp{x};
#endif
            if (test==0) {
                char i,j;
                int h,k;
                R hr,hi,zr,zi,re,im;
                row>>i>>j>>h>>k>>hr>>hi>>zr>>zi>>re>>im;
                require(row && (i=='x' || i=='y') && (j=='x' || j=='y'),"Malformed signed check");
                tag+=std::string(1,i)+j+std::to_string(h)+std::to_string(k);
                const C H=i==j && h==k?x.scalar*R(h):C{};
                const C Z=i!=j && h==k?(i=='x'?x.axial:-x.axial):C{};
                R diff=std::max({std::abs(H-C(hr,hi)),std::abs(Z-C(zr,zi)),std::abs(H+Z-C(re,im))});
#ifdef CHECK_GLUON_LEPTON
                auto axis=[](char a){return spinas::cvector(a=='x'?1:0,a=='y'?1:0);};
                diff=std::max(diff,std::abs(sp.linear(axis(i),axis(j),h,k)-C(re,im)));
#endif
                const R scale=std::abs(C(hr,hi))+std::abs(C(zr,zi));
                if (scale) signed_peak=std::max(signed_peak,diff/scale);
                require(diff<=3e-12L*scale,"Signed scalar or axial mismatch at "+tag);
            } else {
                R predicted=x.averaged(),ref;
                if (test==1) {
                    int i,j,h,k;
                    row>>i>>j>>h>>k;
                    require(bool(row),"Missing helicities");
                    for (int n:{i,j,h,k}) tag+=std::to_string(n);
                    predicted=8*std::norm(x.helicity({i,j,h,k}));
#ifdef CHECK_GLUON_LEPTON
                    R sum=0;
                    for (unsigned a=0;a<8;++a) for (unsigned b=0;b<8;++b)
                        sum+=std::norm(sp.amp(i,j,h,k,a,b));
                    require(std::abs(sum-predicted)<=2e-13L*predicted,"SPINAS helicity mismatch");
                    predicted=sum;
#endif
                }
                row>>ref;
                require(row && std::isfinite(ref) && std::isfinite(predicted),"Malformed square");
                if (predicted==0) {
                    null_peak=std::max(null_peak,std::abs(ref));
                    require(std::abs(ref)<1e-28L,"Expected a forbidden spin or massless pair at "+tag);
                } else {
                    const R err=std::abs((predicted-ref)/predicted);
                    auto& peak=test==1?spin_peak:avg_peak;
                    peak=std::max(peak,err);
                    require(err<1e-8L,"MadLoop mismatch at "+tag+" fractional error "+std::to_string(err));
                }
            }
            require(rows.insert(tag).second,"Duplicate check at "+tag);
            ++count[test];
        }
    }
    require(cache.size()==18 && count[0]==288 && count[1]==180 && count[2]==18,"Incomplete check");
    for (std::string f:{"e","m","l","ne","nm","nl"}) {
        const gluon_leptons process(sm,f);
        const auto text=process.elastic_squared_formula().mathematica_compact();
        const bool massive=f.size()==1;
        if (massive)
            require(text.find("LoopT")!=text.npos && text.find("LoopSimplex")!=text.npos &&
                    text.find("LoopS,")==text.npos,"Invalid spacelike symbolic projection");
        require(process.elastic_squared(0)==0,"Forward amplitude must vanish");
        const R test_t=-1.e-6L;
        const R check=simplex_sum(sm,process.elastic_squared_formula(),test_t);
        require(std::abs(check-process.elastic_squared(test_t))<=1.e-10L*check,
                "Symbolic integration disagrees with the spacelike moments");
        for (R t:{-1.e-30L,-1.e-12L,-.01L,-50000.L,-250000.L}) {
            const R sq=process.elastic_squared(t);
            require(std::isfinite(sq) && (massive?sq>0:sq==0),"Invalid spacelike spin sum");
#ifdef CHECK_GLUON_LEPTON
            require(gluon_lepton_project::point::elastic_squared(process,t)==sq,"Crossed SPINAS mismatch");
#endif
        }
        bool failed=false;
        try { process.elastic_squared(1); } catch (const std::invalid_argument&) { failed=true; }
        require(failed,"Timelike input to spacelike channel");
    }
    const auto pole=gluon_leptons(sm,"e").evaluate(inputs.mz);
    require(std::norm(pole.axial)>0 && std::isfinite(std::norm(pole.axial)),"False Z pole");
    std::cout<<"288 signed checks "<<signed_peak<<", 180 MadLoop helicities "<<spin_peak
             <<", 18 MadLoop averages "<<avg_peak<<", absolute null "<<null_peak<<'\n';
}
