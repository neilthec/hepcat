// From the checkout root, use cmake -S csource -B tests/results/loop-build
// cmake --build tests/results/loop-build --target hepcat-sm-loop-inventory
// tests/results/loop-build/hepcat-sm-loop-inventory models tests/results/sm-loop-inventory
//
// The structural inventory counts external slots, irrespective of cancellations
// in spin, flavor or color sums. Nothing here certifies a finished amplitude.
#include "loop_sewing.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

namespace {
using namespace hepcat::loop_sewing;
using hepcat::model;
using std::string;
namespace fs=std::filesystem;

void require(bool ok,const string& why) {
    if (!ok) throw std::runtime_error(why);
}
string names(const species& fields) {
    string result;
    for (const auto& f:fields) {
        if (!result.empty()) result+=" ";
        result+=f;
    }
    return result;
}
species sorted(species fields) {
    std::sort(fields.begin(),fields.end());
    return fields;
}

// A loop with a single corner and two independent currents is still
// part of the amplitude. A single current feeding that corner is a
// one-point insertion. Do not count the latter again as a leg correction.
struct tally {
    std::array<unsigned,5> links{};
    unsigned proper{},external{},vacuum{},closed{},half{};
    unsigned amputated() const {return links[1]+links[2]+links[3]+links[4];}
};
tally count(const planner& plan,const species& legs) {
    tally t;
    options all;
    all.amputate_external=false;
    all.include_one_point_insertions=true;
    require(plan.for_each_configuration(legs,[&](const configuration& item) {
        const auto& c=item.loop.corners;
        if (c.size()==1 && c.front().attachment.children.size()==1) {
            ++t.vacuum;
            return true;
        }
        if (legs.size()>2) for (const auto& corner:c) {
            for (const auto* root:corner.attachment.children)
                if (unsigned(__builtin_popcountll(root->leaves))+1==legs.size()) {
                    ++t.external;
                    return true;
                }
        }
        ++t.links.at(c.size());
        t.proper+=item.branches.empty();
        t.closed+=item.loop.closed_fermion;
        t.half+=item.loop.symmetry_divisor==2;
        return true;
    },all),"Interrupted enumeration");
    return t;
}

// Account for both field replacements on external legs and a possible
// off-diagonal two-point insertion on the link between two cubic ends.
// Keep these flags distinct from the actual value of a counterterm.
struct supports {
    std::set<species> born,external_mix,internal_mix;
    explicit supports(const planner& plan,const model& sm) {
        std::map<string,std::set<species>> branches;
        std::set<string> neutral;
        for (const auto& block:plan.interactions()) {
            born.insert(block.ports);
            for (unsigned i=0;i<block.ports.size();++i) {
                species rest=block.ports;
                const auto link=rest[i];
                rest.erase(rest.begin()+i);
                const auto& p=sm.particle(link);
                if (p.color==1 && p.spin2==2 && plan.conjugate(link)==link)
                    neutral.insert(link);
                if (rest.size()==2) branches[link].insert(rest);
            }
        }
        for (const auto& [a,first]:branches) for (const auto& [b,second]:branches) {
            const bool diagonal=plan.conjugate(a)==b;
            if (!diagonal && !(neutral.count(a) && neutral.count(b))) continue;
            for (const auto& l:first) for (const auto& r:second)
                (diagonal?born:internal_mix).insert(sorted({l[0],l[1],r[0],r[1]}));
        }
        for (const auto& tree:born) for (unsigned i=0;i<tree.size();++i) {
            if (!neutral.count(tree[i])) continue;
            for (const auto& f:neutral) if (f!=tree[i]) {
                auto replacement=tree;
                replacement[i]=f;
                external_mix.insert(sorted(replacement));
            }
        }
    }
};

struct basis {
    species active;
    std::map<string,long double> mass;
    std::map<string,std::vector<int>> helicities;
    explicit basis(const planner& plan,const model& sm) {
        const auto pars=hepcat::validation::model_parameters(sm);
        std::set<string> ports;
        for (const auto& block:plan.interactions())
            ports.insert(block.ports.begin(),block.ports.end());
        for (const auto& f:ports) {
            const auto& p=sm.particle(f);
            require(ports.count(plan.conjugate(f)),"Missing antiparticle "+f);
            const auto m=p.mass=="0"?0.L:pars.at(p.mass);
            require(m.imag()==0 && std::isfinite(m.real()) && m.real()>=0,"Bad mass "+f);
            mass[f]=m.real();
            auto& h=helicities[f];
            if (p.mass!="0" || !p.spin2) {
                for (int j=-p.spin2;j<=p.spin2;j+=2) h.push_back(j);
            } else if (p.spin2==2) h={-2,2};
            else if (p.spin2==1 && (p.auxiliary=="L" || p.auxiliary=="R"))
                h.push_back((p.name==f)==(p.auxiliary=="L")?-1:1);
            else throw std::invalid_argument("Unknown helicity content of "+f);
            active.push_back(f);
        }
    }
    // Return all labelled states in a fixed order. Keep both +- and -+
    // on identical particles since their momentum labels are distinct.
    std::vector<std::vector<int>> spins(const species& fields) const {
        std::vector<std::vector<int>> result(1);
        for (const auto& f:fields) {
            std::vector<std::vector<int>> more;
            for (auto& prior:result) for (const int h:helicities.at(f)) {
                more.push_back(prior);
                more.back().push_back(h);
            }
            result.swap(more);
        }
        return result;
    }
};

struct totals {
    unsigned scanned{},candidates{},tree{},loop_only{},color_zero{},external_only{};
    unsigned helicities{},open{},two_to_two{},decays{},proper{},configurations{};
};

struct inventory {
    const model& sm;
    planner plan;
    supports support;
    basis states;
    std::array<totals,5> summary{};
    std::ofstream table,crossings,spins;
    std::map<species,unsigned> keys;
    bool check;
    explicit inventory(const model& m,const fs::path& output)
        :sm(m),plan(sm),support(plan,m),states(plan,m),check(output=="--check") {
        if (!check) {
            fs::create_directories(output);
            auto open=[&](std::ofstream& stream,const string& file) {
                stream.exceptions(std::ios::badbit|std::ios::failbit);
                stream.open(output/file);
            };
            open(table,"families.tsv");
            open(crossings,"crossings.tsv");
            open(spins,"spins.tsv");
            table<<"legs\tfamily\trole\ttree_support\texternal_mixing\tinternal_mixing"
                 <<"\tamputated\tproper\tlinks1\tlinks2\tlinks3\tlinks4\tclosed_fermion\thalf_weight"
                 <<"\texternal_leg\tone_point\tspin_slots\topen_decays\topen_scatterings\n";
            crossings<<"family\tincoming_indices\tincoming\toutgoing\tkinematics\n";
            spins<<"family\tall_incoming\ttwice_helicities\n";
        }
    }
    string label(const species& fields) const {
        auto compact=fields;
        for (auto& f:compact) if (states.mass.at(f)==0 && sm.particle(f).spin2==2 &&
                                   f.size()>2 && f.substr(f.size()-2)==".+")
            f.resize(f.size()-2);
        return names(compact);
    }
    std::pair<unsigned,unsigned> channels(const species& legs) {
        unsigned decays=0,scattering=0;
        if (legs.size()==2) return {};
        std::set<species> seen;
        const auto all=(1u<<legs.size())-1;
        for (unsigned mask=1;mask<all;++mask) {
            species from,to;
            string indices;
            long double a=0,b=0;
            for (unsigned i=0;i<legs.size();++i) {
                const auto& f=legs[i];
                if ((mask>>i)&1) {
                    from.push_back(f);
                    a+=states.mass.at(f);
                    indices+=std::to_string(i+1);
                } else {
                    to.push_back(plan.conjugate(f));
                    b+=states.mass.at(f);
                }
            }
            if (!seen.insert(from).second) continue;
            string kind;
            if (from.size()==2 && to.size()==2) {
                kind="scattering";
                ++scattering;
            } else {
                const bool decay=from.size()==1;
                const auto gap=decay?a-b:b-a;
                if (gap>0) {
                    kind=decay?"decay":"fusion";
                    if (decay) ++decays;
                } else kind=gap==0?"threshold":"closed";
            }
            if (!check) crossings<<label(legs)<<'\t'<<indices<<'\t'<<label(from)
                                 <<'\t'<<label(to)<<'\t'<<kind<<'\n';
        }
        return {decays,scattering};
    }
    void visit(const species& legs) {
        const auto n=legs.size();
        auto& total=summary[n];
        ++total.scanned;
        const auto c=count(plan,legs);
        const bool tree=support.born.count(legs);
        const bool ext=support.external_mix.count(legs),internal=support.internal_mix.count(legs);
        if (!c.amputated() && !c.external && !c.vacuum && !tree && !ext && !internal) return;
        auto reversed=legs;
        std::reverse(reversed.begin(),reversed.end());
        auto count_default=[&](bool proper) {
            unsigned number=0;
            options opt;
            opt.proper_only=proper;
            require(plan.for_each_configuration(reversed,[&](const configuration&){
                ++number;
                return true;
            },opt),"Interrupted check");
            return number;
        };
        require(count_default(false)==c.amputated() && count_default(true)==c.proper,
                "Configuration check failed on "+names(legs));
        unsigned adjoint=0,fundamental=0;
        for (const auto& f:legs) {
            const int color=std::abs(sm.particle(f).color);
            if (color==3) ++fundamental;
            else if (color==8) ++adjoint;
            else require(color==1,"Unsupported color representation");
        }
        const bool forbidden=adjoint==1 && !fundamental;
        const bool external_only=!c.amputated() && !tree && !ext && !internal;
        string role=n==2?"two-point":tree?"tree-present":"no-tree";
        if (forbidden) {role="one-adjoint";++total.color_zero;}
        else if (external_only) {role="external-only";++total.external_only;}
        const auto slots=n==2?std::vector<std::vector<int>>{}:states.spins(legs);
        const auto [decays,scattering]=channels(legs);
        if (!forbidden && !external_only) {
            ++total.candidates;
            total.tree+=tree;
            total.loop_only+=!tree && n>2;
            total.proper+=c.proper>0;
            total.configurations+=c.amputated();
            total.helicities+=slots.size();
            total.open+=decays || scattering;
            total.decays+=decays;
            total.two_to_two+=scattering;
            keys[legs]=c.amputated();
        }
        if (check) return;
        table<<n<<'\t'<<label(legs)<<'\t'<<role<<'\t'<<tree<<'\t'<<ext<<'\t'<<internal
             <<'\t'<<c.amputated()<<'\t'<<c.proper;
        for (int i=1;i<=4;++i) table<<'\t'<<c.links[i];
        table<<'\t'<<c.closed<<'\t'<<c.half<<'\t'<<c.external<<'\t'<<c.vacuum<<'\t'<<slots.size()
             <<'\t'<<decays<<'\t'<<scattering<<'\n';
        for (const auto& slot:slots) {
            auto process=legs;
            for (unsigned i=0;i<n;++i) if (states.mass.at(legs[i])==0 &&
                                             sm.particle(legs[i]).spin2==2 && slot[i]<0)
                process[i]=sm.antiparticle(legs[i]);
            spins<<label(legs)<<'\t'<<names(process)<<'\t';
            for (unsigned i=0;i<n;++i) spins<<(i?" ":"")<<slot[i];
            spins<<'\n';
        }
    }
    void scan(unsigned remaining,unsigned start,species& legs) {
        if (!remaining) return visit(legs);
        for (unsigned i=start;i<states.active.size();++i) {
            legs.push_back(states.active[i]);
            scan(remaining-1,i,legs);
            legs.pop_back();
        }
    }
    void run() {
        const unsigned size=states.active.size();
        std::cout<<"Active incoming fields "<<size<<"\n"
                 <<" n   scanned  candidates   tree  no-tree   proper    terms   spins   open   1->n   2->2  1-adj   leg-only\n";
        for (unsigned n=2;n<=4;++n) {
            species legs;
            scan(n,0,legs);
            const auto& t=summary[n];
            std::cout<<std::setw(2)<<n;
            for (auto x:{t.scanned,t.candidates,t.tree,t.loop_only,t.proper,t.configurations,
                         t.helicities,t.open,t.decays,t.two_to_two,t.color_zero,t.external_only})
                std::cout<<std::setw(8)<<x;
            std::cout<<'\n';
            unsigned all=1;
            for (unsigned i=0;i<n;++i) all=all*(size+i)/(i+1);
            require(t.scanned==all,"Incomplete species enumeration");
        }
        for (const auto& [fields,number]:keys) {
            species dual;
            for (const auto& f:fields) dual.push_back(plan.conjugate(f));
            const auto other=keys.find(sorted(dual));
            require(other!=keys.end() && other->second==number,"Charge conjugation "+names(fields));
        }
        if (check) {
            // Regression counts for the elementary SM table, not filters.
            const std::array<unsigned,3> two{20,0,3},three{71,566,13},four{297,4467,37};
            auto totals_match=[&](unsigned n,const auto& expected) {
                const auto& t=summary[n];
                require(std::array{t.candidates,t.helicities,t.color_zero}==expected,
                        "Model 1 census changed at "+std::to_string(n)+" legs");
            };
            totals_match(2,two);
            totals_match(3,three);
            totals_match(4,four);
            require(summary[3].tree==54 && summary[4].tree==257 &&
                    summary[3].decays==39 && summary[4].decays==119 &&
                    summary[4].two_to_two==1553,"Tree support or phase space changed");
        } else {
            table.close();
            crossings.close();
            spins.close();
        }
        std::cout<<"Structural support only. No amplitude is validated by this inventory.\n";
    }
};
} // namespace

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Use hepcat-sm-loop-inventory models OUTPUT_DIR or models --check");
    const model sm(argv[1],1,"SM",4);
    inventory(sm,argv[2]).run();
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
