// Transport a neutral cubic vertex between two different weak-charge families.
// Both chiral coefficients have to agree with the target model independently.
#include "../SM-5-point/native-partners.hpp"
#include <iostream>

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("Expected model directory and test output directory");
    const hepcat::model vertices(argv[1], 1, "SM");
    hepcat::validation_report conditioning;
    conditioning.checks.push_back({"Spurious","Kinematic denominator cancellation",hepcat::check_outcome::pass,15,{}});
    hepcat::numerical_check replay;
    replay.kind="Feynman";
    replay.status=hepcat::check_outcome::pass;
    replay.replays=1;
    conditioning.numerical.push_back(replay);
    if (native_partners::needs_independent_order(conditioning)) return 1;
    conditioning.numerical.front().kind="FinalReduction";
    if (!native_partners::needs_independent_order(conditioning)) return 1;
    conditioning.checks.front().samples=0;
    if (native_partners::needs_independent_order(conditioning)) return 1;
    const native_partners::names source{"c", "C", "Z"}, target{"d", "D", "Z"};
    const auto original = vertices.retrieve_amplitude(source);
    const auto expected = vertices.retrieve_amplitude(target);
    if (original.str() == "0" || expected.str() == "0") return 1;

    const std::filesystem::path scratch(argv[2]);
    std::filesystem::create_directories(scratch);
    const auto first = scratch / "source.expr";
    { std::ofstream out(first); out.exceptions(std::ios::badbit | std::ios::failbit); out << original.str(); }
    native_partners::catalog sources(vertices);
    sources.remember("source", source, first, original.complexity(), original.leaf_count());
    // A later ledger containing a larger expression must preserve the simpler input.
    sources.remember("source", source, scratch / "unused.expr", original.complexity() + 1, 0);
    native_partners::names masses;
    for (const auto& leg : target) masses.push_back(vertices.particle(leg).mass);
    const auto images = sources.candidates("target", target, masses);
    hepcat::Algebra algebra;
    std::vector<hepcat::Id> external;
    for (const auto& m : masses) external.push_back(algebra.parse(m));
    algebra.setKinematics(std::move(external), {});
    if (images.empty() ||
        algebra.simplify(algebra.parse(images.front().str())) != algebra.simplify(algebra.parse(expected.str()))) {
        std::cerr << "Weak-charge substitution did not reproduce the target vertex.\n";
        return 1;
    }
    // Distinct terms have a genuinely larger tree under the native score.
    // Raising one expression to a power still stores its base just once.
    std::string many_terms = "Plus[";
    for (int power = 1; power <= 12; ++power) {
        if (power > 1) many_terms += ",";
        many_terms += "Power[" + expected.str() + "," + std::to_string(power) + "]";
    }
    const hepcat::amp_expression large(many_terms + "]", masses);
    const auto other = scratch / "large.expr";
    { std::ofstream out(other); out.exceptions(std::ios::badbit | std::ios::failbit); out << large.str(); }
    sources.remember("target", target, other, large.complexity(), large.leaf_count());
    const auto ranked = sources.candidates("target", target, masses);
    if (ranked.size() < 2 || ranked.front().str() != images.front().str() ||
        ranked.at(1).complexity() != large.complexity()) {
        std::cerr << "A much smaller symmetry candidate should precede the saved target.\n";
        return 1;
    }
    // Both transformations reverse a photon helicity. Only CP interchanges
    // the charged massive legs. A weak interaction can distinguish the images.
    native_partners::catalog weak_sources(vertices);
    const auto marker = scratch / "chiral.expr";
    const std::string angle = R"(SpinorChain[Spinor["Spin","Angle",1],Spinor["Spin","Angle",4]])";
    { std::ofstream out(marker); out.exceptions(std::ios::badbit | std::ios::failbit); out << angle; }
    weak_sources.remember("plus", {"e","E","A.+","W+","W-"}, marker, 1, 1);
    const auto opposite = weak_sources.candidates("minus", {"e","E","A.-","W+","W-"},
                                                  {"Me","Me","0","MW","MW"});
    std::set<hepcat::Id> obtained;
    for (const auto& candidate : opposite) obtained.insert(algebra.parse(candidate.str()));
    for (const auto* square : {R"(SpinorChain[Spinor["Spin","Square",1],Spinor["Spin","Square",4]])",
                               R"(SpinorChain[Spinor["Spin","Square",2],Spinor["Spin","Square",5]])"}) {
        if (!obtained.count(algebra.parse(square))) {
            std::cerr << "Missing an independent helicity-reversing transformation.\n";
            return 1;
        }
    }
    const auto fixed_order = weak_sources.candidates("minus", {"e","E","A.-","W+","W-"},
                                                      {"Me","Me","0","MW","MW"}, true);
    if (fixed_order.size()!=1 || algebra.parse(fixed_order.front().str())!=
        algebra.parse(R"(SpinorChain[Spinor["Spin","Square",1],Spinor["Spin","Square",4]])")) {
        std::cerr << "Fixed-order candidates must preserve every external leg.\n";
        return 1;
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
