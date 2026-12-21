#include "sm_three_zero.hpp"
#include "sm_linked_spinas.hpp"
#include "model.hpp"
#include <set>

namespace hepcat::sm_loop {
void write_cubic_zero_spinas(const model& sm,const std::vector<cubic_legs>& families,
                             const std::filesystem::path& dir) {
    if (families.empty()) throw std::invalid_argument("No external states requested");
    std::vector<cubic_projection> states;
    std::set<cubic_legs> seen;
    for (const auto& legs:families) {
        if (!seen.insert(legs).second) throw std::invalid_argument("Duplicate projection");
        states.push_back(project_cubic(sm,legs));
        if (!states.back().zero) throw std::invalid_argument("The spin or color projection survives");
    }
    const auto folder=dir/"formulas";
    std::filesystem::create_directories(folder);
    auto info=linked::file(dir/"families.tsv");
    info<<"index\tlegs\tproducts\tspin_states\n";
    std::string table;
    for (unsigned i=0;i<families.size();++i) {
        const auto& legs=families[i];
        const auto& x=states[i];
        const auto& h=x.spins;
        const auto n=std::to_string(i+1);
        linked::formula(folder,"cubic"+n,*x.zero);
        info<<n<<'\t'<<legs[0]<<' '<<legs[1]<<' '<<legs[2]<<'\t'<<x.products<<'\t'
            <<h[0].size()*h[1].size()*h[2].size()<<'\n';
        table+="    case "+n+":\n";
        for (unsigned k=0;k<3;++k) {
            table+="        if (true";
            for (const auto spin:h[k])
                table+=" && h["+std::to_string(k)+"]!="+std::to_string(spin);
            table+=") throw std::invalid_argument(\"Invalid spin\");\n";
        }
        table+="        return {};\n";
    }
    const auto header=R"cpp(#pragma once
#include <spinas.h>
#include <array>
#include <stdexcept>

namespace projected {
// All momenta are on shell and incoming. Each channel was proved to
// vanish before export. There is no need to assign real decay momenta.
inline cdouble amp(unsigned id,std::array<int,3> h) {
    switch (id) {
)cpp"+table+R"cpp(    default: throw std::invalid_argument("No proof for this family");
    }
}
} // namespace projected
)cpp";
    const auto program=R"cpp(#include "projected.hpp"
#include <iostream>
int main() {
    unsigned count=0;
)cpp"+[&]{
        std::string calls;
        for (unsigned i=0;i<states.size();++i) {
            const auto& h=states[i].spins;
            for (auto a:h[0]) for (auto b:h[1]) for (auto c:h[2])
                calls+="    if (projected::amp("+std::to_string(i+1)+",{"+std::to_string(a)+","+
                    std::to_string(b)+","+std::to_string(c)+"})!=cdouble{}) return 1;\n    ++count;\n";
        }
        return calls;
    }()+R"cpp(    try {projected::amp(0,{0,0,0}); return 1;} catch(const std::invalid_argument&) {}
    try {projected::amp(1,{4,4,4}); return 1;} catch(const std::invalid_argument&) {}
    std::cout<<count<<" projected spin choices\n";
}
)cpp";
    linked::project(dir,"projected",header.c_str(),program.c_str());
}
} // namespace hepcat::sm_loop
