#include "sm_three_zero.hpp"
#include "sm_ew.hpp"
#include "model.hpp"
#include <algorithm>
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <set>

using namespace hepcat::sm_loop;
namespace {
void check(bool x,const std::string& note) {if (!x) throw std::logic_error(note);}
void charge(const hepcat::model& sm,const std::string& folder) {
    auto p=model_ew_inputs(sm);
    for (int i=1;i<=2;++i) {
        p.scale=i*p.mz;
        const auto mixing=electroweak(sm,p).on_shell().za;
        for (auto x:{std::abs(mixing.uv),std::abs(mixing.ir),std::abs(mixing.finite)})
            check(x<1.e-13L,"External neutral mixing projection");
    }
    std::ifstream file(folder+"/threshold-zero-reference/charge.csv");
    std::string line;
    check(std::getline(file,line) && line=="field,partner_mass,mu,part,uv,finite","Missing charge reference");
    std::set<std::pair<std::string,int>> tested;
    while (std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string f,part;
        long double m,scale,u,v;
        check(bool(row>>f>>m>>scale>>part>>u>>v),"Malformed charge check");
        if (part!="total") continue;
        const auto idx=f=="ne"?6:f=="nm"?7:f=="nl"?8:9;
        const auto n=scale<1.5L*p.mz?1:2;
        check(idx<9 && std::abs(m-p.masses[idx])<1e-13L && std::abs(scale-n*p.mz)<1e-11L,
              "Wrong charge masses or scale");
        check(tested.emplace(f,n).second && std::abs(u)+std::abs(v)<1e-34L,"Charge projection");
        check(project_cubic(sm,{"A",f,sm.antiparticle(f)}).rule==exclusion::neutral_charge,
              "Missing chiral charge identity");
    }
    check(tested.size()==6,"Incomplete charges");
}
}
int main(int argc,char** argv) try {
    check(argc==3,"Supply models and checks paths");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::vector<std::pair<cubic_legs,exclusion>> zero={
        {{"A","A","A"},exclusion::massless_exchange},{{"A","G","G"},exclusion::reversed_trace},
        {{"A","Z","Z"},exclusion::equal_mass_exchange},{{"A","h","h"},exclusion::scalar_exchange},
        {{"Z","Z","Z"},exclusion::symmetric_vector_triple},{{"Z","h","h"},exclusion::scalar_exchange},
        {{"A","ne","Ne"},exclusion::neutral_charge},{{"A","nm","Nm"},exclusion::neutral_charge},
        {{"A","nl","Nl"},exclusion::neutral_charge}};
    unsigned count=0,spins=0;
    for (auto entry:zero) {
        auto& f=entry.first;
        std::sort(f.begin(),f.end());
        do {
            const auto x=project_cubic(sm,f);
            check(x.zero && x.rule==entry.second && x.products>0 && x.zero->plain_text()=="0",
                  "No full cancellation for "+f[0]+" "+f[1]+" "+f[2]);
            ++count;
            spins+=x.spins[0].size()*x.spins[1].size()*x.spins[2].size();
        } while(std::next_permutation(f.begin(),f.end()));
    }
    for (const auto& f:std::vector<cubic_legs>{{"G","G","G"},{"A","Z","h"},{"A","A","h"},
        {"A","W+","W-"},{"Z","Z","h"},{"h","h","h"},{"Z","ne","Ne"},{"A","e","E"},
        {"G","u","U"},{"Z","W+","W-"}}) {
        check(!project_cubic(sm,f).zero,"False exclusion "+f[0]+" "+f[1]+" "+f[2]);
    }
    charge(sm,argv[2]);
    std::cout<<count<<" zero orderings and "<<spins<<" spin slots, 6 charge projections\n";
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
