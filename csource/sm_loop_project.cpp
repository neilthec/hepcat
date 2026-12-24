#include "sm_loop_project.hpp"
#include "sm_loop_selectors.hpp"

#include "model.hpp"
#include "reduce.hpp"
#include "sm_boson_pair.hpp"
#include "sm_charged_boson.hpp"
#include "sm_closed_pair_spinas.hpp"
#include "sm_cubic_scalar_spinas.hpp"
#include "sm_decay_current_spinas.hpp"
#include "sm_elastic_pair.hpp"
#include "sm_ew.hpp"
#include "sm_four_gluon.hpp"
#include "sm_four_higgs_spinas.hpp"
#include "sm_gluon_current.hpp"
#include "sm_gluon_fusion.hpp"
#include "sm_gluon_lepton.hpp"
#include "sm_gluon_quark.hpp"
#include "sm_gluon_triplet.hpp"
#include "sm_leptonic_current.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_loop_clients.hpp"
#include "sm_neutral_boson.hpp"
#include "sm_neutral_decay_spinas.hpp"
#include "sm_neutral_elastic.hpp"
#include "sm_neutral_pair.hpp"
#include "sm_neutrino_boson.hpp"
#include "sm_pair_exchange.hpp"
#include "sm_pair_gluon.hpp"
#include "sm_pair_spinas.hpp"
#include "sm_quark_pair.hpp"
#include "sm_radiative_higgs.hpp"
#include "sm_scalar_vectors.hpp"
#include "sm_semileptonic_current.hpp"
#include "sm_spin_labels.hpp"
#include "sm_static_gluon.hpp"
#include "sm_static_spinas.hpp"
#include "sm_three_zero.hpp"
#include "sm_two_point_spinas.hpp"
#include "sm_ww_spinas.hpp"

#include <array>
#include <functional>
#include <map>
#include <sstream>
#include <stdexcept>

namespace hepcat {
namespace {
namespace fs = std::filesystem;
using namespace sm_loop;
using labels = std::vector<std::string>;

std::string join(const labels& fields, char separator = ' ') {
    std::string out;
    for (const auto& f : fields) {
        if (!out.empty()) out += separator;
        out += f;
    }
    return out;
}

labels split(const std::string& selector) {
    std::istringstream stream(selector);
    labels fields;
    for (std::string item; std::getline(stream,item,'.');) fields.push_back(item);
    return fields;
}

// The only omitted four-point sectors are the exact color exclusions.
// Check the external representations again before writing an identically
// zero client. In particular an unimplemented selector must never be zero.
struct color_exclusion {
    labels masses;
    std::vector<std::vector<int>> spins;

    color_exclusion(const model& sm, const labels& legs) {
        loop_sewing::planner plan(sm);
        unsigned adjoints = 0;
        for (const auto& leg : legs) {
            const auto name = spin_labels::resolve(sm,plan,leg);
            const auto& p = sm.particle(name);
            if (p.color == 8) ++adjoints;
            else if (p.color != 1) throw std::invalid_argument("Not a single adjoint");
            masses.push_back(p.mass);
            spins.push_back(spin_labels::spins(p,name));
        }
        if (legs.size() != 4 || adjoints != 1)
            throw std::invalid_argument("Missing one-loop projection for " + join(legs));
    }

    void write(const model& sm, const fs::path& dir) const {
        fs::create_directories(dir/"formulas");
        Algebra a(&sm.algebra());
        linked::formula(dir/"formulas","color_zero",amp_expression(a,a.integer(0),masses));
        std::ostringstream header, program;
        header << R"cpp(#pragma once
#include <spinas.h>
#include <array>
#include <stdexcept>

namespace color_zero {
// One adjoint and three singlets contain no color singlet.
inline cdouble amp(std::array<int,4> h) {
)cpp";
        program << R"cpp(#include "color_zero.hpp"
#include <iostream>
int main() {
    unsigned count = 0;
)cpp";
        for (unsigned i = 0; i < spins.size(); ++i) {
            header << "    if (true";
            program << "    for (int h" << i << " : {";
            for (int h : spins[i]) {
                header << " && h[" << i << "] != " << h;
                program << h << ",";
            }
            header << ") throw std::invalid_argument(\"Invalid spin\");\n";
            program << "})\n";
        }
        header << R"cpp(    return {};
}
inline ldouble amp2() { return 0; }
} // namespace color_zero
)cpp";
        program << R"cpp(    {
        if (color_zero::amp({h0,h1,h2,h3}) != cdouble{}) return 1;
        ++count;
    }
    std::cout << "Single-adjoint color exclusion, " << count << " spin choices\n";
}
)cpp";
        linked::project(dir,"color_zero",header.str().c_str(),program.str().c_str());
    }
};

using emitter = std::function<void(const fs::path&)>;
struct project {
    std::string key;
    std::string group;
    emitter write;
    std::string supplement;
    std::string subdirectory;
    labels supplementary_legs;
    emitter write_supplement;

    project(std::string name, emitter fn, const labels& parameters = {})
        : key(std::move(name)), group(key), write(std::move(fn)) {
        if (!parameters.empty()) group += "." + join(parameters,'.');
    }

    void add(std::string name, std::string folder, labels legs, emitter fn) {
        group += "+" + name;
        supplement = std::move(name);
        subdirectory = std::move(folder);
        supplementary_legs = std::move(legs);
        write_supplement = std::move(fn);
    }
};

struct shared_client {
    const char* name;
    void (*write)(const model&,const fs::path&);
};

// These existing clients expose several channels with runtime arguments.
// Share the same compiled code for all of their selectors.
const std::map<std::string, shared_client> shared_clients = {
    {"two",          {"two",write_two_point_spinas}},
    {"AWW",          {"static-vector",write_static_vector_spinas}},
    {"ZWW",          {"vector-triplet",write_vector_triplet_spinas}},
    {"closedpair",   {"closed-pairs",write_closed_pair_spinas}},
    {"current",      {"charged-decays",write_decay_current_spinas}},
    {"decay",        {"neutral-decays",write_neutral_decay_spinas}},
    {"ggg",          {"three-gluon",write_gluon_triplet_spinas}},
    {"hWW",          {"scalar-vectors",write_scalar_vectors_spinas}},
    {"hZZ",          {"scalar-vectors",write_scalar_vectors_spinas}},
    {"hhh",          {"cubic-scalar",write_cubic_scalar_spinas}},
    {"radiative",    {"radiative-higgs",write_radiative_higgs_spinas}},
    {"static",       {"static-moments",write_static_spinas}},
    {"staticgluon",  {"static-gluon",write_static_gluon_spinas}},
    {"chargedboson", {"charged-boson",clients::charged_boson}},
    {"elastic",      {"elastic-pair",clients::elastic_pair}},
    {"exchangepair", {"exchange-pair",clients::exchange_pair}},
    {"fourgluon",    {"four-gluon",clients::four_gluon}},
    {"gluoncurrent", {"gluon-current",clients::gluon_current}},
    {"gluonfusion",  {"gluon-fusion",clients::gluon_fusion}},
    {"gluonlepton",  {"gluon-lepton",clients::gluon_lepton}},
    {"hhhh",         {"four-higgs",write_four_higgs_spinas}},
    {"leptonic",     {"leptonic-current",clients::leptonic_current}},
    {"neutralboson", {"neutral-boson",clients::neutral_boson}},
    {"neutralelastic",{"neutral-elastic",clients::neutral_elastic}},
    {"neutralpair",  {"neutral-pair",clients::neutral_pair}},
    {"quarkleptons", {"quark-leptons",clients::quark_leptons}},
    {"neutraltransfer", {"neutral-transfer",clients::neutral_transfer}},
    {"semileptonic", {"semileptonic-current",clients::semileptonic_current}}
};

project route(const model& sm, const labels& legs, const labels& selectors) {
    if (sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Use the elementary constructive SM model for a loop project");

    if (selectors.empty()) {
        color_exclusion zero(sm,legs);
        return {"color-zero", [&sm,zero](const auto& dir){zero.write(sm,dir);}, legs};
    }
    const auto fields = split(selectors.front());
    const auto& kind = fields.at(0);
    const auto universal = shared_clients.find(kind);
    if (universal != shared_clients.end()) {
        const auto client = universal->second;
        return {client.name, [&sm,client](const auto& dir){client.write(sm,dir);}};
    }

    // Parameterized projects freeze their species when the code is written.
    // Use the actual provider crossing, not the user's arbitrary leg order.
    const auto x = fields.at(1), y = fields.at(2);
    if (kind == "projection") {
        const auto z = fields.at(3);
        return {"cubic-zeros", [&sm,x,y,z](const auto& dir) {
            write_cubic_zero_spinas(sm,{cubic_legs{x,y,z}},dir);
        }, {x,y,z}};
    }
    if (kind == "bosonpair" || kind == "bosontransfer") {
        project p("boson-pair", [x,y](const auto& dir) {
            clients::boson_pair(dir,x,y,false);
        }, {x,y});
        const auto& f = sm.particle(y);
        if (x == "W+W-" && f.color == 1 && f.mass != "0") {
            p.add("ww","ww",{y,sm.antiparticle(y),"W+","W-"},[&sm,y](const auto& dir) {
                write_ww_spinas(sm,y,dir,model_ew_inputs(sm));
            });
        }
        return p;
    }
    if (kind == "gluonquark" || kind == "gluontransfer") {
        // The last digit indexes the symbolic color projection. The
        // numerical client handles all color components of the same pair.
        if (x.empty() || x.back() < '0' || x.back() > '9')
            throw std::invalid_argument("Expected a color projection for " + x);
        const auto pair = x.substr(0,x.size()-1);
        return {"gluon-quark", [pair,y](const auto& dir) {
            clients::boson_pair(dir,pair,y,true);
        }, {pair,y}};
    }
    if (kind == "neutrinoboson") {
        return {"neutrino-boson", [x,y](const auto& dir) {
            clients::neutrino_boson(dir,x,y);
        }, {x,y}};
    }
    if (kind == "quarkpair" || kind == "quarkcurrent" || kind == "quarktransfer" || kind == "weaktransfer") {
        const auto channel = kind == "weaktransfer" ? quark_channel::weak_transfer :
                             kind == "quarktransfer" ? quark_channel::transfer :
                             kind == "quarkpair" ? quark_channel::neutral : quark_channel::charged;
        return {kind == "weaktransfer" ? "weak-transfer" :
                kind == "quarktransfer" ? "quark-transfer" : kind == "quarkpair" ? "quark-pair" : "quark-current",
                [x,y,channel](const auto& dir) {
                    clients::quark_pair(dir,x,y,channel);
                }, {x,y}};
    }
    if (kind == "gluonpair" && sm.particle(x).mass == "0") {
        // The chiral electroweak and gluon corrections have separate
        // clients. Both take the neutrino and quark species at run time.
        project p("neutral-pair", [&sm](const auto& dir){clients::neutral_pair(sm,dir);});
        p.add("pair-gluon","qcd",sm_loop_formula_legs(sm,legs,selectors.front()),
              [&sm](const auto& dir){clients::pair_gluon(sm,dir);});
        return p;
    }
    if (kind == "ewpair" || kind == "gluonpair") {
        return {"pairs", [&sm,x,y](const auto& dir) {
            write_pair_spinas(sm,x,y,dir,model_ew_inputs(sm));
        }, {x,y}};
    }
    throw std::invalid_argument("No SPINAS exporter for " + selectors.front());
}

void check_client(const fs::path& dir) {
    for (const auto* name : {"CMakeLists.txt","run.cpp"}) {
        const auto path = dir/name;
        if (!fs::is_regular_file(path) || !fs::file_size(path))
            throw std::runtime_error("Missing SPINAS project file " + path.string());
    }
    for (const auto& entry : fs::directory_iterator(dir))
        if (entry.is_regular_file() && entry.path().extension() == ".hpp" && entry.file_size())
            return;
    throw std::runtime_error("Missing SPINAS header in " + dir.string());
}

} // namespace

std::string sm_loop_project_key(const model& sm, const labels& legs, loop_order mode) {
    return route(sm,legs,sm_loop_selectors(sm,legs,mode)).key;
}

std::string sm_loop_project_group(const model& sm, const labels& legs, loop_order mode) {
    return route(sm,legs,sm_loop_selectors(sm,legs,mode)).group;
}

void write_sm_loop_project(const model& sm, const labels& legs, const fs::path& dir, loop_order mode) {
    const auto selectors = sm_loop_selectors(sm,legs,mode);
    const auto p = route(sm,legs,selectors);
    if (dir.empty() || (fs::exists(dir) && (!fs::is_directory(dir) || !fs::is_empty(dir))))
        throw std::invalid_argument("Choose an empty directory for a new SPINAS project");
    fs::create_directories(dir);
    p.write(dir);
    check_client(dir);
    if (p.write_supplement) {
        fs::create_directories(dir/p.subdirectory);
        p.write_supplement(dir/p.subdirectory);
        check_client(dir/p.subdirectory);
    }

    auto manifest = sm_loop::linked::file(dir/"process.tsv");
    manifest << "requested_all_incoming\tcanonical_all_incoming\tselector\tproject\tdirectory\n";
    auto row = [&](const labels& canonical, const std::string& selector,
                   const std::string& key, const std::string& folder) {
        manifest << join(legs) << '\t' << join(canonical) << '\t' << selector
                 << '\t' << key << '\t' << folder << '\n';
    };
    if (selectors.empty()) row(legs,"single-adjoint-color-exclusion",p.key,".");
    for (const auto& selector : sm_loop_all_projections(sm,legs,mode)) {
        const auto canonical = sm_loop_formula_legs(sm,legs,selector,mode);
        if (p.supplement == "pair-gluon" && selector.rfind("gluonpair.",0) == 0)
            row(canonical,selector,p.supplement,p.subdirectory);
        else
            row(canonical,selector,p.key,".");
    }
    if (p.supplement == "ww")
        row(p.supplementary_legs,"crossed-W-pair",p.supplement,p.subdirectory);
    manifest.close();
#ifdef HEPCAT_SM_HOST_ROOT
    const fs::path hosts = HEPCAT_SM_HOST_ROOT;
#else
    const auto hosts = fs::absolute(fs::path(__FILE__).parent_path()/"sm_loop_hosts");
#endif
    fs::copy_file(hosts/"run_spinas.py", dir/"run_spinas.py");
}

} // namespace hepcat
