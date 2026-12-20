#include "loop_sewing.hpp"
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::loop_sewing;
using tally = std::array<std::size_t,3>;
using histogram = std::map<std::size_t,tally>;

void check(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

template<class F> void rejects(const F& f) {
    try { f(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Expected invalid input to be rejected");
}

histogram count(const planner& builder, const species& legs, options opt={}) {
    histogram bins;
    const auto& m = builder.blocks().vertices;
    check(builder.for_each_configuration(legs,[&](const configuration& term) {
        const auto& loop = term.loop;
        mask seen = 0;
        unsigned powers = 0;
        auto verify = [&](const join& j, mask leaves, species ports) {
            powers += j.block->ports.size()-2;
            mask used = 0;
            for (const auto* child : j.children) {
                ports.push_back(builder.internal_field(child->field));
                check(!(used & child->leaves),"Overlapping children");
                used |= child->leaves;
                if (opt.proper_only) check(child->terms.empty(),"Composite proper branch");
                if (child->terms.empty()) check(child->field==legs.at(__builtin_ctzll(child->leaves)),
                                                "Lost an external helicity");
            }
            std::sort(ports.begin(),ports.end());
            check(ports==j.block->ports,"Unmatched sewing ports");
            check(used==leaves,"Missing labels");
        };
        const corner* previous=&loop.corners.back();
        for (const auto& c : loop.corners) {
            check(!(seen & c.leaves),"Repeated external label");
            seen |= c.leaves;
            verify(c.attachment,c.leaves,{previous->next,builder.conjugate(c.next)});
            previous=&c;
            check(c.shift==(&c==&loop.corners.back()?0:seen),"Incorrect loop momentum routing");
        }
        for (const auto& [branch,product] : term.branches)
            verify(*product,branch->leaves,{builder.conjugate(branch->field)});
        check(seen==(~mask{} >> (64-legs.size())) && powers==legs.size(),"One-loop degree");
        mask endpoints = 0;
        for (const auto& [a,b] : term.endpoints) {
            check(m.particle(legs.at(a)).name==legs[a] && m.particle(legs.at(b)).antiname==legs[b],
                  "Invalid fermion flow");
            endpoints |= (mask{1}<<a) | (mask{1}<<b);
        }
        for (unsigned i=0; i<legs.size(); ++i)
            check(((endpoints>>i)&1)==unsigned(m.particle(legs[i]).spin2%2),"Fermion pairing");
        auto& bin = bins[loop.corners.size()];
        ++bin[0];
        bin[1] += loop.symmetry_divisor==2;
        bin[2] += loop.closed_fermion;
        return true;
    },opt), "Incomplete traversal");
    return bins;
}

void inventory(const planner& builder,const std::string& file) {
    std::ifstream csv(file);
    std::map<std::string,histogram> expected;
    std::string line;
    check(bool(std::getline(csv,line)),"Missing independent loop inventory");
    while (std::getline(csv,line)) {
        const auto delim=line.find(',');
        const auto process=line.substr(0,delim);
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream input(line.substr(delim+1));
        std::size_t length;
        tally t;
        check(bool(input>>length>>t[0]>>t[1]>>t[2]),"Invalid loop reference row");
        check(expected[process].emplace(length,t).second,"Duplicate loop reference row");
    }
    tally total{};
    for (const auto& [process,bins] : expected) {
        std::istringstream in(process);
        species legs{std::istream_iterator<std::string>(in),{}};
        const auto actual = count(builder,legs);
        if (actual != bins) {
            for (const auto& [k,t] : actual)
                std::cerr<<process<<" length "<<k<<" found "<<t[0]<<" "<<t[1]<<" "<<t[2]<<"\n";
            throw std::runtime_error("Independent inventory mismatch for "+process);
        }
        for (const auto& [k,t] : actual)
            for (unsigned i=0;i<3;++i) total[i]+=t[i];
    }
    check(expected.size()>=28,"Incomplete test inventory");
    std::cout<<expected.size()<<" SM processes, "<<total[0]<<" configurations, "<<total[1]
             <<" with half weight, "<<total[2]<<" with a closed fermion loop.\n";
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Expected models directory and inventory");
    const hepcat::model sm(argv[1],1,"SM",4);
    planner builder(sm);
    const auto& blocks=builder.interactions();
    check(blocks.size()==62 && std::count_if(blocks.begin(),blocks.end(),[](auto& b){
        return b.ports.size()==3; })==54,"Missing or duplicate interaction families");
    for (const auto& b : blocks)
        check(!b.rows.empty() || !b.open_contacts.empty() || !b.adjoint_contact.empty(),"Missing tensor");
    inventory(builder,argv[2]);
    const species photons{"h","A.+","A.+"};
    const auto same=count(builder,photons);
    check(same==count(builder,{"A.-","h","A.+"}) && same.at(2)[0]==1,"Open polarization slot");
    check(count(builder,{"e","e","A.+"}).empty(),"Charge violation");
    check(count(builder,{"u","S","W-"}).empty(),"Unexpected quark mixing");
    check(count(builder,{"h","h"},{true,true,false}).at(1)[0]==15,"Tadpole insertions");
    check(count(builder,{"e","E","A.+"},{false,false,false})==
          histogram{{1,{2,0,0}},{2,{38,0,27}},{3,{4,0,0}}},"External insertions");
    check(count(builder,{"e","E","A.+"},{false,true,false}).at(1)==tally{72,4,60},
          "All one-point insertions");
    check(count(builder,{"W+","W-","Z","h"},{true,false,true})==
          histogram{{3,{14,0,0}},{4,{41,0,27}}},"Proper vector products");
    check(count(builder,{"e","E","E","e"},{true,false,true}).size()==1,"Proper vertex");
    const species higher{"u","U","G.+","G.-","G.+","G.-","A.+","A.-"};
    unsigned calls=0;
    check(!builder.for_each_configuration(higher,[&](const configuration& t) {
        ++calls;
        check(t.loop.corners.size()==8,"Unexpected first loop");
        return false;
    }) && calls==1,"Early stop");
    check(!builder.for_each_cycle(species(64,"h"),[](const cycle& c) {
        check(c.corners.size()==64 && c.corners.back().leaves==(mask{1}<<63),"High mask bit");
        return false;
    }),"Full-width external labels");
    rejects([&]{ builder.for_each_cycle({"e","e"},{}); });
    rejects([&]{ builder.for_each_configuration({"e","E"},{}); });
    rejects([&]{ count(builder,{}); });
    rejects([&]{ count(builder,{"e","E","unknown"}); });
    rejects([&]{ count(builder,species(65,"h")); });
    const auto root=std::filesystem::path(argv[1]).parent_path();
    const hepcat::model reference(root/"tests/reference-models/calchep",1,"SM");
    check(reference.is_feynman(),"Expected independent reference");
    rejects([&]{ planner forbidden(reference); });
    const hepcat::model catalog(argv[1],2,"SM",4);
    const planner paired(hepcat::make_sewing_model(sm,catalog));
    check(count(paired,photons)==same && count(paired,{"W+","W-","Z","h"})==
          count(builder,{"W+","W-","Z","h"}),"Catalog changes sewing inputs");
    return 0;
} catch(const std::exception& err) {
    std::cerr<<err.what()<<'\n';
    return 1;
}
