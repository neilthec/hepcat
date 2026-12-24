#include "sm_loop_monte_carlo.hpp"
#include "sm_ew.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_loop_selectors.hpp"
#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
namespace fs=std::filesystem;
struct channel {
    std::string project,key;
    std::vector<std::string> legs; // physical, in the generated SPINAS crossing
    bool born=false;
    std::string reason;
};

channel unavailable(std::string reason) {
    return {"","",{},false,std::move(reason)};
}

channel describe(const model& sm,const std::vector<std::string>& incoming, loop_order mode) {
    if (incoming.size()==2)
        return unavailable("A two-point insertion alone has no decay or scattering phase space.");
    if (std::any_of(incoming.begin(),incoming.end(),[](auto& l){return l.find('.')!=l.npos;}))
        return unavailable("The integration hosts sum external helicities. Request the unpolarized family.");
    const auto selectors=sm_loop_selectors(sm,incoming,mode);
    if (selectors.empty())
        return unavailable("There is no nonzero physical matrix element for integration.");
    std::istringstream key(selectors.front());
    std::string family,pair,field;
    std::getline(key,family,'.');
    std::getline(key,pair,'.');
    std::getline(key,field,'.');
    if (family=="radiative") {
        if (pair=="gg") return {"radiative",pair,{"h","G","G"}};
        if (pair=="za") return {"radiative",pair,{"h","Z","A"}};
        if (pair=="aa") return {"radiative",pair,{"h","A","A"}};
    }
    if (family=="current") {
        std::string second;
        std::getline(key,second,'.');
        return {"charged",pair,{pair,field,second},true};
    }
    if (family=="decay" && pair=="Z" && field.size()==2 && field.front()=='n')
        return {"neutral",field,{"Z",field,sm.antiparticle(field)},true};
    if (family=="ewpair" || (family=="gluonpair" && sm.particle(pair).mass!="0"))
        return {"pair_closed",pair,{pair,sm.antiparticle(pair),field,sm.antiparticle(field)},true};
    if (family=="neutralpair" || (family=="gluonpair" && sm.particle(pair).mass=="0") ||
        (family=="exchangepair" && sm.particle(field).mass=="0"))
        return {family=="exchangepair"?"exchange_pair":"neutral_pair",pair,
                {pair,sm.antiparticle(pair),field,sm.antiparticle(field)},true};
    // The selector already records the independent crossing in
    // all-incoming order. Restore just the two outgoing labels.
    if (incoming.size()==4) {
        auto physical=sm_loop_formula_legs(sm,incoming,selectors.front(),mode);
        for (unsigned i:{2u,3u})
            if (physical[i]!="G" && physical[i]!="A")
                physical[i]=sm.antiparticle(physical[i]);
        if (family=="fourgluon") return {"four_gluon","GGGG",physical,true};
        if (family=="gluontransfer") {
            if (physical[2]=="G")
                return unavailable("A final gluon requires an infrared-safe jet selection.");
            return {"gluon_quark",pair.substr(0,pair.size()-1),physical,true};
        }
        if (family=="bosontransfer") return {"boson_transfer",pair,physical,true};
        if (family=="bosonpair") return {"boson_pair",pair,physical,true};
        if (family=="chargedboson") return {"charged_boson",pair,physical,true};
        if (family=="semileptonic") return {"semileptonic_current",pair,physical,true};
        if (family=="leptonic") return {"leptonic_current",pair,physical,true};
        if (family=="elastic") return {"elastic_pair",pair,physical,true};
        if (family=="weaktransfer") return {"weak_transfer",pair,physical,true};
        if (family=="quarkleptons") return {"quark_leptons",pair,physical,true};
        if (family=="neutraltransfer") return {"neutral_transfer",pair,physical,true};
        if (family=="exchangepair") return {"exchange_pair",pair,physical,true};
        if (family=="quarkpair" || family=="quarkcurrent" || family=="quarktransfer")
            return {"quark_pair",pair,physical,true};
        if (family=="gluonquark") return {"gluon_quark",pair.substr(0,pair.size()-1),physical,true};
    }
    // With only photons, scalars and zero or two gluons in this
    // four-boson singlet, reversing the charged loop cancels odd
    // photon multiplicity. A weak neutral current would invalidate it.
    if ((family=="neutralboson" || family=="gluonfusion") &&
        std::all_of(incoming.begin(),incoming.end(),[](const auto& x) {
            return x=="A" || x=="h" || x=="G";
        }) && std::count(incoming.begin(),incoming.end(),"A")%2)
        return unavailable("The amplitude vanishes by charge reversal. No survey is needed.");
    if (family=="gluonfusion") {
        if (pair=="W+W-") return {"gluon_fusion",pair,{"G","G","W+","W-"}};
        return {"gluon_fusion",pair,{"G","G",pair.substr(0,1),pair.substr(1)}};
    }
    if (family=="gluoncurrent")
        return {"gluon_current",pair,{"G","G","G",pair.substr(1)}};
    if (family=="gluonlepton") {
        if (sm.particle(pair).mass=="0")
            return unavailable("The massless lepton projection vanishes. A zero integrand cannot train a survey.");
        return {"gluon_lepton",pair,{"G","G",pair,sm.particle(pair).antiname}};
    }
    if (family=="neutralboson" || family=="neutralelastic")
        return {family=="neutralboson"?"neutral_boson":"neutral_elastic",pair,
                {pair.substr(0,1),pair.substr(1,1),pair.substr(2,1),pair.substr(3)},family=="neutralelastic"};
    if (family=="neutrinoboson")
        return {"neutrino_boson",pair,{pair.substr(0,1),pair.substr(1),field,sm.particle(field).antiname},
                pair=="ZZ" || pair=="Zh"};
    if (family=="hhhh") return {"four_higgs","hhhh",{"h","h","h","h"},true};
    if (incoming.size()==3)
        return unavailable("This three-point projection has no implemented nonzero open decay.");
    return unavailable("No finite integrated observable is implemented for this crossing. A virtual coefficient alone cannot supply real radiation and infrared subtraction.");
}

// In units of one third of the positron charge. The particle table
// stores one row for both members of the conjugate pair.
int thirds(const model& sm,const std::string& name) {
    if (name=="A" || name=="G") return 0;
    const auto& p=sm.particle(name);
    const int sign=p.name==name?1:-1;
    switch (std::abs(p.pdg)) {
        case 1: case 3: case 5: return -sign;
        case 2: case 4: case 6: return 2*sign;
        case 11: case 13: case 15: return -3*sign;
        case 24: return 3*sign;
        case 12: case 14: case 16: case 23: case 25: return 0;
        default: throw std::invalid_argument("Unknown electric charge in model 1");
    }
}

long double mass(const model& sm,const ew_inputs& x,const std::string& field) {
    const auto& species=sm.particle((field=="A" || field=="G") ? field+".+" : field);
    if (species.mass=="0") return 0;
    switch (std::abs(species.pdg)) {
        case 6: return x.masses[0];
        case 5: return x.masses[1];
        case 4: return x.masses[2];
        case 3: return x.masses[3];
        case 2: return x.masses[4];
        case 1: return x.masses[5];
        case 11: return x.masses[6];
        case 13: return x.masses[7];
        case 15: return x.masses[8];
        case 23: return x.mz;
        case 24: return x.mw;
        case 25: return x.mh;
    }
    throw std::invalid_argument("Unknown external mass in SM loop host");
}
}

std::vector<std::string> integration_legs(const model& sm, const std::vector<std::string>& incoming, loop_order mode) {
    return describe(sm, incoming, mode).legs;
}

void write_monte_carlo(const model& sm,const std::vector<std::string>& incoming,const fs::path& dir,
                       loop_order mode) {
    const auto c=describe(sm,incoming,mode);
    auto info=linked::file(dir/"integration.json");
    info<<std::setprecision(17);
    if (!c.reason.empty()) {
        info<<"{\n  \"status\": \"unavailable\",\n  \"reason\": "<<std::quoted(c.reason)<<"\n}\n";
        return;
    }
    if (!fs::is_regular_file(dir/(c.project+".hpp")))
        throw std::runtime_error("Missing "+c.project+" SPINAS project for the host export");
    const auto x=model_ew_inputs(sm);
    const bool decay=c.legs.size()==3;
    const bool charged_beam=c.project=="pair_closed";
    const bool final_radiation=c.project=="neutral_pair" && sm.particle(c.legs[2]).mass!="0";
    const bool inclusive=charged_beam || final_radiation;
    const bool inclusive_qcd=inclusive && sm.particle(c.legs[2]).color==3;
    if (inclusive_qcd && final_radiation && !fs::is_regular_file(dir/"qcd"/"pair_gluon.hpp"))
        throw std::runtime_error("Missing the final-state gluon SPINAS project");
    const bool resolved=c.project=="quark_leptons" || c.project=="boson_transfer" || c.project=="weak_transfer" || c.project=="neutral_transfer" || c.project=="boson_pair" || c.project=="charged_boson" ||
        c.project=="gluon_quark" || c.project=="quark_pair" || c.project=="leptonic_current" ||
        c.project=="semileptonic_current" || c.project=="elastic_pair" ||
        (c.project=="exchange_pair" && (sm.particle(c.legs[0]).mass!="0" ||
                                       sm.particle(c.legs[2]).mass!="0"));
    const bool gluon=resolved && c.project!="charged_boson" &&
        (c.project=="gluon_quark" || c.project=="quark_leptons" ||
         (c.project=="boson_transfer" && sm.particle(c.legs[1]).color==3) ||
         (c.project!="boson_transfer" && sm.particle(c.legs[2]).color==3) || ((c.project=="neutral_transfer" || c.project=="weak_transfer") && sm.particle(c.legs[1]).color==3) ||
         (c.project=="semileptonic_current" && sm.particle(c.legs[0]).color==3));
    const bool charged=c.project=="charged";
    const bool strong=charged && sm.particle(c.legs[1]).color==3;
    info<<"{\n  \"status\": \"available\",\n  \"provider\": "<<std::quoted(c.project)
        <<",\n  \"channel\": "<<std::quoted(c.key)
        <<",\n  \"weight\": \""<<(c.project=="four_gluon"?"NLO QCD gluon jets, MSbar incident gluons":resolved?(gluon?"NLO EW + QCD with radiation veto":"NLO EW with radiation veto"):strong?"NLO EW + QCD inclusive":charged?"NLO EW inclusive":
        inclusive_qcd?"NLO EW + QCD inclusive":inclusive?"NLO EW inclusive, no QCD":c.born?"Born + 2 Re(Born* virtual)":"loop squared")<<"\","
        <<"\n  \"incoming_count\": "<<(decay?1:2)<<",\n  \"legs\": [";
    for (unsigned i=0;i<c.legs.size();++i)
        info<<(i?", ":"")<<std::quoted(c.legs[i]);
    info<<"],\n  \"masses\": [";
    for (unsigned i=0;i<c.legs.size();++i)
        info<<(i?", ":"")<<mass(sm,x,c.legs[i]);
    info<<"],\n  \"model\": {\"mz\": "<<x.mz<<", \"mw\": "<<x.mw<<", \"mh\": "<<x.mh
        <<", \"alpha\": "<<x.alpha<<", \"alpha_s\": "<<model_alpha_s(sm)<<", \"scale\": "<<x.scale
        <<", \"fermions\": [";
    for (unsigned i=0;i<x.masses.size();++i) info<<(i?", ":"")<<x.masses[i];
    info<<"]},\n  \"widths\": 0,\n  \"pdf\": false,\n  \"energy_GeV\": "<<(decay?mass(sm,x,c.legs[0]):500)
        <<",\n  \"abs_cos_max\": "<<(decay||inclusive?1.:.8);
    if (c.project=="four_gluon") {
        info<<",\n  \"sampling\": \"signed smooth\",\n  \"radiation\": \"gluon jets\","
            <<"\n  \"jet_radius\": 0.4,\n  \"soft_slicing\": 0.001,\n  \"collinear_slicing\": 0.000001";
    }
    if (c.project=="gluon_quark")
        info<<",\n  \"incident_subtraction\": \"MSbar\",\n  \"factorization_scale_GeV\": "<<x.scale;
    if (resolved) {
        info<<",\n  \"radiation\": \"massive subtraction\",\n  \"maximum_radiated_fraction\": 0.04,"
            <<"\n  \"sampling\": \"signed smooth\",\n  \"real_gluon\": "<<(gluon?"true":"false")
            <<",\n  \"outgoing_charge_thirds\": [";
        int total=0;
        for (unsigned i=0;i<4;++i) {
            const int q=(i<2?-1:1)*thirds(sm,c.legs[i]);
            if (q && !mass(sm,x,c.legs[i])) throw std::logic_error("Massless charged emitter");
            info<<(i?", ":"")<<q;
            total+=q;
        }
        if (total) throw std::logic_error("Inconsistent charge crossing in real-emission project");
        info<<"]";
    }
    if (c.project=="four_higgs") info<<",\n  \"sampling\": \"coherent-minus-loop\"";
    if (inclusive_qcd) info<<",\n  \"inclusive_qcd\": true,\n  \"sampling\": \"signed smooth\"";
    if (final_radiation) info<<",\n  \"radiation\": \"inclusive final pair\"";
    if (charged_beam) info<<",\n  \"minimum_pair_mass_GeV\": 400";
    info<<"\n}\n";
#ifdef HEPCAT_SM_HOST_ROOT
    const fs::path hosts=HEPCAT_SM_HOST_ROOT;
#else
    const auto hosts=fs::absolute(fs::path(__FILE__).parent_path()/"sm_loop_hosts");
#endif
    linked::file(dir/"run_hosts.py")
        <<"#!/usr/bin/env python3\nfrom pathlib import Path\nimport os, sys\n"
        <<"sys.path.insert(0, os.environ.get('HEPCAT_SM_HOST_ROOT', "<<std::quoted(hosts.string())<<"))\n"
        <<"from integrate import main\nif __name__ == '__main__':\n    main(Path(__file__).resolve().parent)\n";
}
} // namespace hepcat::sm_loop
