// Fast host export smoke test. Actual integrations require external installations.
#include "one_loop.hpp"
#include "sm_loop_monte_carlo.hpp"
#include "sm_loop_hosts/particle/inclusive.hpp"
#include "validation_numeric.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace fs=std::filesystem;
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply models and a scratch directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto dir=fs::path(argv[2])/std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count());
    if (!fs::create_directories(dir)) throw std::runtime_error("Scratch path exists");
    unsigned n=0;
    auto check=[&](std::vector<std::string> legs,bool available,const std::string& text) {
        const auto out=dir/std::to_string(++n);
        hepcat::construct_one_loop(legs,sm).write_spinas(out);
        std::ifstream in(out/"integration.json");
        const std::string manifest(std::istreambuf_iterator<char>(in),{});
        if (manifest.find(text)==manifest.npos ||
            manifest.find(available?"\"available\"":"\"unavailable\"")==manifest.npos ||
            fs::is_regular_file(out/"run_hosts.py")!=available)
            throw std::runtime_error("Unexpected integration plan in "+out.string());
        fs::remove_all(out);
    };
    check({"A","A","h"},true,R"("legs": ["h", "A", "A"])");
    check({"h","h","h","h"},true,"coherent-minus-loop");
    check({"E","G","e","G"},true,R"("legs": ["G", "G", "e", "E"])");
    check({"e","E","m","M"},true,"minimum_pair_mass_GeV");
    check({"ne","Ne","Z"},true,R"("legs": ["Z", "ne", "Ne"])");
    check({"Z","b","B"},true,"NLO EW + QCD inclusive");
    check({"ne","Ne","m","M"},true,"inclusive final pair");
    check({"ne","Ne","b","B"},true,R"("inclusive_qcd": true)");
    check({"e","E","d","D"},true,"signed smooth");
    check({"e","E","t","T"},true,"NLO EW + QCD inclusive");
    check({"ne","Ne","e","E"},true,"massive subtraction");
    check({"A","A","m","M"},true,"massive subtraction");
    check({"u","U","t","T"},true,R"("real_gluon": true)");
    check({"G","G","G","G"},true,"gluon jets");
    check({"e","E"},false,"two-point");
    check({"G","G","ne","Ne"},false,"vanishes");
    // Test the host selection before incurring the cost of writing
    // every linear polarization of a neutral four-boson project.
    for (const std::vector<std::string>& v:std::vector<std::vector<std::string>>{
            {"A","A","A","h"}, {"A","h","h","h"}, {"G","G","h","A"}}) {
        hepcat::sm_loop::write_monte_carlo(sm,v,dir);
        std::ifstream in(dir/"integration.json");
        const std::string manifest(std::istreambuf_iterator<char>(in),{});
        if (manifest.find("charge reversal")==manifest.npos || fs::exists(dir/"run_hosts.py"))
            throw std::runtime_error("Unexpected survey for a vanishing loop");
    }
    fs::remove(dir/"integration.json");
    fs::remove(dir);
    const auto in=hepcat::validation::model_parameters(sm);
    auto mass=[&](const std::string& field) {
        const auto& name=sm.particle(field).mass;
        return name=="0"?0.L:in.at(name).real();
    };
    using namespace hepcat::sm_loop;
    unsigned widths=0,signed_sums=0;
    for (const auto& [p,a,b]:decay_current_channels(sm)) {
        const auto f=sew_decay_current(sm,p,a,b);
        const auto v=evaluate_decay_current(f,sm);
        const auto x=inclusive_decay_weight(sm,f,v,mass(p),mass(a),mass(b));
        if (x<0) ++signed_sums;
        if (!std::isfinite(x)) throw std::runtime_error("Invalid width for "+p+" "+a+" "+b);
        ++widths;
    }
    if (signed_sums!=2) throw std::runtime_error("Changed model-1 signed decay sums");
    if (widths!=28) throw std::runtime_error("Missing charged decay current");
    std::cout<<widths<<" finite inclusive decay weights\n";

    std::cout<<n<<" particle-list export checks\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
