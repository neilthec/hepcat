// CTest supplies the models and independent MadLoop/MadGraph references.
#include "sm_massive_pair.hpp"
#include "model.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_symbolic_inputs.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

using namespace hepcat;
using namespace hepcat::sm_loop;

namespace {
using R=long double;
void check(bool ok,const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}
struct errors {
    R rel=0,abs=0;
    void compare(R x,R y,const std::string& line,R floor=2.e-14L,R tolerance=2.e-8L) {
        const R d=std::abs(x-y);
        abs=std::max(abs,d);
        if(std::abs(y)>floor) rel=std::max(rel,d/std::abs(y));
        if (!(d<=floor+tolerance*std::abs(y))) {
            std::cerr<<std::setprecision(15)<<"got "<<x<<" expected "<<y<<'\n';
            throw std::runtime_error(line);
        }
    }
};
template<class F> void rows(const std::string& name,F fn) {
    std::ifstream in(name);
    std::string text;
    check(bool(std::getline(in,text)),"Missing CSV "+name);
    while(std::getline(in,text)) {
        if(text.empty())continue;
        std::replace(text.begin(),text.end(),',',' ');
        std::istringstream line(text);
        std::string id;
        line>>id;
        fn(id,line,text);
        check(!line.fail(),"Truncated "+text);
    }
}

ew_inputs point(const std::string& id) {
    ew_inputs in;
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    if(id=="nb") in.masses[1]=4.7L;
    return in;
}
massive_current_options prescription(const std::string& id) {
    massive_current_options opt;
    if(id=="nb")opt.charge_at_mz={"b"};
    return opt;
}
// Substitute the tensor masters in an exported expression. This checks
// the signs, chord order, pole labels and the choice of internal masses
// independently of the numerical contraction loop.
void symbolic_check(const model& sm,const massive_pair_formula& f,ew_inputs in,
                    std::array<int,4> h) {
    const R s=250000,z=.3L;
    const auto q=massive_pair_helicity(f,sm,h);
    const auto x=evaluate_massive_pair(f,sm,s,z,in).helicity(h);
    Algebra a;
    validation::parameters values;
    for (const auto& [name,value]:symbolic::bindings(sm,in)) values[name]=value;
    values["LoopS"]=s;
    values["LoopCosTheta"]=z;
    auto scalar=[&](Id i){return validation::evaluate_scalar(a,i,values);};
    auto tree=scalar(validation_detail::import_expression(a,q.tree));
    check(std::abs(x.coefficient.tree-tree)<1.e-12L,"Symbolic Born projection");
    std::map<Id,Id> memo;
    std::map<std::string,pair_laurent> masters;
    auto convert=[&](auto& self,Id id)->Id {
        if (memo.count(id))return memo.at(id);
        auto node=a.node(id);
        if(node.head=="LoopPairD" || node.head=="LoopPairC" || node.head=="LoopPairB") {
            const auto& args=node.args;
            const int n=node.head.back()-'A'+1;
            const int i=int(scalar(args.at(0)).real()),j=int(scalar(args.at(1)).real());
            std::vector<R> s,m;
            for(unsigned k=2;k<args.size();++k)
                (k+n<args.size()?s:m).push_back(scalar(args[k]).real());
            const auto t=pair_integrals(s,m,in.scale);
            const auto label="integral"+std::to_string(id);
            masters[label]=i<0?t.metric:i&&j?t.tensor[i-1][j-1]:i?t.vector[i-1]:t.scalar;
            return memo[id]=a.atom(label);
        }
        if (node.args.empty() || node.head=="ModelParameter") return id;
        for (auto& arg:node.args) arg=self(self,arg);
        return memo[id]=a.call(node.head,node.args);
    };
    auto id=convert(convert,validation_detail::import_expression(a,q.boxes));
    auto compare=[&](auto part,auto ref) {
        for(auto& [label,v]:masters)values[label]=v.*part;
        check(std::abs(scalar(id)-ref)<2.e-11L,"Symbolic connecting integral");
    };
    compare(&pair_laurent::finite,x.boxes.finite);
    compare(&pair_laurent::uv,x.boxes.uv);
    compare(&pair_laurent::ir,x.boxes.ir);
    check(!masters.empty() && q.loop.leaf_count()>q.boxes.leaf_count(),"Missing symbolic product");
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Supply model and reference directories");
    model sm(argv[1],1,"SM",4);
    const std::string path=std::string(argv[2])+"/";
    std::map<std::string,massive_pair_formula> f;
    f.emplace("nt",sew_massive_pair(sm,"ne","t"));
    f.emplace("et",sew_massive_pair(sm,"e","t"));
    f.emplace("nb",sew_massive_pair(sm,"ne","b"));
    for(auto h:{std::array<int,4>{-1,1,-1,1},std::array<int,4>{1,-1,1,1}})
        symbolic_check(sm,f.at("et"),point("et"),h);
    symbolic_check(sm,f.at("nb"),point("nb"),{-1,1,1,-1});
    std::cout<<"Three exact tree and tensor projections tested numerically.\n";
    using key=std::tuple<std::string,R,R,R>;
    std::map<key,massive_pair_result> data;
    std::set<std::pair<key,std::array<int,4>>> spins;
    unsigned nonzero=0;
    R uv=0;
    for (bool fixed:{false,true}) {
        std::array<errors,4> peak{};
        rows(path+(fixed?"helicity":"virtual")+".csv",[&](auto id,auto& line,const auto& text){
            ew_inputs in=point(id);
            R energy,cosine;
            line>>in.mz>>in.mw>>in.mh>>in.masses[0]>>in.masses[1]>>in.scale>>in.alpha>>energy>>cosine;
            key label{id,energy,cosine,in.scale};
            auto compare=[&](const auto& x,R norm){
                int i=0;
                for(R result:{x.born,x.double_pole,x.single_pole,x.finite}) {
                    R ref=0; line>>ref;
                    peak[i++].compare(norm*result,ref,text);
                }
            };
            if(!fixed) {
                auto x=evaluate_massive_pair(f.at(id),sm,energy*energy,cosine,in,prescription(id));
                for(const auto& v:x.channels) {
                    auto d=std::abs(v.coefficient.uv);
                    check(d<1.e-10L,"Residual UV pole "+text);
                    uv=std::max(uv,d);
                }
                check(data.emplace(label,x).second,"Duplicate point");
                compare(x,.25L);
            } else {
                std::array<int,4> tags{};
                for(auto& i:tags)line>>i;
                check(spins.emplace(label,tags).second,"Repeated helicity");
                auto x=data.at(label).helicity(tags);
                if(x.born>0)++nonzero;
                compare(x,1);
            }
        });
        std::cout<<(fixed?"Helicities":"Averages")<<"   Born    double    single    finite\n";
        for(auto x:peak) std::cout<<std::setw(16)<<x.rel;
        std::cout<<"  relative\n";
        for(auto x:peak) std::cout<<std::setw(16)<<x.abs;
        std::cout<<"  absolute\n";
    }
    check(data.size()==30 && spins.size()==480 && nonzero==160,"Incomplete spin scan");
    std::cout<<data.size()<<" points, "<<spins.size()<<" helicities, "<<nonzero
             <<" nonzero. Largest UV coefficient "<<uv<<std::endl;
    errors real,angular,integral,born;
    std::set<std::tuple<std::string,R,R,R>> samples;
    rows(path+"real.csv",[&](auto id,auto& line,const auto& text){
        R E,r,c,x,y,v,average=0,ref;
        line>>E>>r>>c>>x>>y;
        check(samples.emplace(id,E,r,c).second,"Duplicate real sample");
        const R half_pi=std::acos(-1.L)/2;
        for(int i=0;i<6;++i) {
            line>>v;
            average+=v/6;
            const R z=i<4?0:i==4?1:-1,phi=i<4?half_pi*(i%2*2+i/2):0;
            angular.compare(massive_pair_radiation(f.at(id),sm,E*E,point(id),x,y,z,phi),
                            v,text,1.e-21L);
        }
        line>>ref;
        check(std::abs(average-ref)<1.e-12L*ref,"Wrong orientation average");
        real.compare(massive_pair_radiation(f.at(id),sm,E*E,point(id),x,y),ref,text,1.e-21L);
    });
    check(samples.size()==36,"Incomplete radiative comparison");
    std::cout<<samples.size()<<" real squares averaged over incident directions. Largest relative error "
             <<real.rel<<". Fixed orientations "<<angular.rel<<std::endl;
    std::set<std::pair<std::string,int>> orders;
    R pole=0,cutoff=0;
    rows(path+"rates.csv",[&](auto id,auto& line,const auto& text){
        auto in=point(id);
        auto opt=prescription(id);
        R E,tree,dbl,single,finite;
        int n;
        line>>E>>in.scale>>n>>tree>>dbl>>single>>finite;
        check(orders.emplace(id,n).second,"Duplicate rate");
        const auto x=integrate_massive_pair(f.at(id),sm,E*E,in,n,opt);
        born.compare(x.born,tree,text,1.e-24L);
        check(x.born_error<1.e-12L*tree,"Born angular integral "+text);
        integral.compare(x.virt.double_pole,dbl,text,1.e-21L);
        integral.compare(x.virt.single_pole,single,text,1.e-21L);
        integral.compare(x.virt.finite,finite,text,1.e-21L);
        pole=std::max(pole,std::abs(x.virt.single_pole+x.real.single_pole)/tree);
        if(n==32) {
            opt.cutoff_fraction=.17L;
            const auto y=integrate_massive_pair(f.at(id),sm,E*E,in,n,opt);
            cutoff=std::max(cutoff,std::abs(x.inclusive-y.inclusive)/tree);
        }
        std::cout<<id<<" "<<n<<"  "<<std::setprecision(12);
        for(R v:{x.born,x.virt.finite,x.real.finite,x.inclusive}) std::cout<<v*389379338.L<<" ";
        std::cout<<"pb\n";
    });
    check(orders.size()==6 && pole<1.e-11L && cutoff<1.e-10L,"Incomplete or unstable rates");
    std::cout<<"Integrated relative differences Born "<<born.rel<<" virtual "<<integral.rel
             <<", net pole / Born "<<pole<<", cutoff change / Born "<<cutoff<<'\n';
    auto reject=[](auto fn){
        try {fn();}catch(const std::invalid_argument&){return;}
        throw std::runtime_error("Invalid inputs accepted");
    };
    const auto in=point("nt");
    reject([&]{sew_massive_pair(sm,"ne","e");});
    reject([&]{evaluate_massive_pair(f.at("nt"),sm,4*173*173,0,in);});
    reject([&]{evaluate_massive_pair(f.at("nt"),sm,250000,1,in);});
    reject([&]{integrate_massive_pair(f.at("et"),sm,250000,in);});
    reject([&]{data.begin()->second.helicity({-1,1,1,0});});
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
