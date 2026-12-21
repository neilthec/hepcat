// Pole projections of MadLoop polynomials at exactly null transfer.
// A nonzero value of an individual group is required for each zero family.
#include "model.hpp"
#include "sm_gluon_triplet.hpp"
#include "sm_static_gluon.hpp"
#include "sm_three_zero.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
using std::string;
using path=std::filesystem::path;
using spin_key=std::tuple<string,int,string,int,int,int>;
R worst=0;

void require(bool value,const string& what) {
    if (!value) throw std::runtime_error(what);
}
void near(C x,C y) {
    const R error=std::abs(x-y)/std::max(1.L,std::abs(y));
    if (!(error<1.e-13L)) {
        std::cerr<<"Got "<<x<<", expected "<<y<<'\n';
        throw std::runtime_error("Threshold discrepancy");
    }
    worst=std::max(worst,error);
}
C read(std::istream& row) {
    R x,y;
    require(bool(row>>x>>y),"Expected complex entry");
    return {x,y};
}
int scale(R mu,const ew_inputs& p) {
    const int n=mu>1.5L*p.mz?2:1;
    near(mu,n*p.mz);
    return n;
}
template<class F>
void records(const path& source,F use) {
    std::ifstream data(source);
    string line;
    require(bool(std::getline(data,line)),"Missing "+source.string());
    while (std::getline(data,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        use(row);
        require(row && (row>>std::ws).eof(),"Wrong fields in "+source.string());
    }
    require(data.eof(),"Error reading "+source.string());
}

void zeros(const hepcat::model& sm,const path& folder,const ew_inputs& p) {
    const std::map<string,cubic_legs> processes{
        {"aaa",{"A","A","A"}},{"agg",{"A","G","G"}},{"azz",{"A","Z","Z"}},
        {"ahh",{"A","h","h"}},{"ane",{"A","ne","Ne"}},{"anm",{"A","nm","Nm"}},
        {"anl",{"A","nl","Nl"}}};
    for (const auto& [key,legs]:processes) {
        const auto x=project_cubic(sm,legs);
        require(x.products && x.zero && x.zero->plain_text()=="0","Missing zero for "+key);
    }
    std::set<spin_key> found;
    std::set<std::pair<string,int>> active;
    records(folder/"zeros.csv",[&](std::istream& row) {
        string name,branch;
        int i,j,k;
        R mu,largest;
        require(bool(row>>name>>mu>>branch>>i>>j>>k>>largest),"Malformed threshold zero");
        const int n=scale(mu,p);
        const bool heavy=name=="azz" || name=="ahh";
        const bool neutrino=name.substr(0,2)=="an";
        require(processes.count(name) && std::isfinite(largest) && largest>=0 &&
                found.emplace(name,n,branch,i,j,k).second,"Invalid zero channel");
        if (heavy) {
            const int states=name=="azz"?3:1;
            require(branch=="massive" && i>=-1 && i<=1 && j>=0 && j<states &&
                    k>=0 && k<states,"Invalid massive axes");
        } else {
            require((branch=="angle" || branch=="square") && std::abs(i)==1 &&
                    std::abs(j)==1 && std::abs(k)==1 &&
                    (!neutrino || (j==-1 && k==1)),"Invalid null spin");
        }
        const auto u=read(row),v=read(row),r2=read(row),a=read(row),b=read(row);
        near(u+a,0);
        near(v+b,0);
        if (!neutrino) { near(r2,0);near(a,0);near(b,0); }
        if (largest>1.e-4L && (!neutrino || (std::abs(a)>1.e-4L && std::abs(r2)>1.e-15L)))
            active.emplace(name,n);
    });
    require(found.size()==148 && active.size()==14,"Incomplete zero set");
}

void triplet(const hepcat::model& sm,const path& folder,ew_inputs p,R alpha) {
    const auto formula=sew_gluon_triplet(sm);
    std::map<int,gluon_triplet_result> results;
    for (int n:{1,2}) {
        p.scale=n*p.mz;
        results.emplace(n,evaluate_gluon_triplet(formula,sm,p,alpha));
    }
    std::set<spin_key> rows;
    records(folder/"triplet.csv",[&](std::istream& row) {
        string q,branch;
        R mu;
        int i,j,k;
        require(bool(row>>q>>mu>>branch>>i>>j>>k),"Malformed triplet");
        const int n=scale(mu,p);
        require((branch=="angle" || branch=="square") && std::abs(i)==1 &&
                std::abs(j)==1 && std::abs(k)==1 &&
                rows.emplace(q,n,branch,i,j,k).second,"Invalid gluon projection");
        const auto& full=results.at(n);
        const auto& [kinetic,cubic]=full.quarks.at(q);
        auto single=full;
        single.proper=kinetic;
        single.cubic=cubic;
        const C a(2,1),b(1,1);
        const auto r=gluon_triplet_project(single,{i,j,k},branch=="angle",{a/2.L,a/(2.L*b),a/b});
        near(read(row),r.total.tree);
        near(read(row),r.proper.uv);
        near(read(row),r.proper.finite);
        near(read(row),-r.proper.uv);
        near(r.proper.ir,0);
    });
    require(rows.size()==192,"Missing quark projection");
}

void magnetic(const hepcat::model& sm,const path& folder,ew_inputs p,R alpha) {
    std::set<std::pair<string,int>> rows;
    records(folder/"static.csv",[&](std::istream& row) {
        string field;
        R mu,u,i,v,r2,du,di,abelian,soft,adjoint;
        require(bool(row>>field>>mu>>u>>i>>v>>r2>>du>>di>>abelian>>soft>>adjoint),
                "Malformed static entry");
        const int n=scale(mu,p);
        require(rows.emplace(field,n).second,"Duplicate static entry");
        p.scale=n*p.mz;
        const auto x=evaluate_static_gluon(sew_static_gluon(sm,field),sm,p,alpha);
        const R a=alpha/(4*std::acos(-1.L));
        near(du,3*a);
        near(di,-3*a);
        near(r2,-8*a/3);
        near(x.vertex_qcd.uv,u-du);
        near(x.vertex_qcd.ir,i-di);
        near(x.vertex_qcd.finite,v);
        near(x.abelian.finite,abelian);
        near(x.adjoint.ir,soft);
        near(x.adjoint.finite,adjoint);
        near(x.abelian.ir,0);
        near(x.abelian.uv,0);
        near(x.adjoint.uv,0);
    });
    require(rows.size()==12,"Missing static color entries");
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Supply models and threshold-madloop directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto p=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    zeros(sm,argv[2],p);
    triplet(sm,argv[2],p,alpha);
    magnetic(sm,argv[2],p,alpha);
    std::cout<<"148 zero, 192 three-gluon quark and 12 static QCD comparisons. "
             <<"Largest scaled error "<<worst<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
