#include "model.hpp"
#include "model_expression.hpp"
#include "amplitude.hpp"
#include "generation_current.hpp"
#include "generation_sew.hpp"
#include "pole_fit.hpp"
#include "residue.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace hepcat;
namespace {
void check(bool ok, const std::string& label) {
    if (!ok) throw std::runtime_error(label);
}
template <class F> void rejects(F f, const std::string& label) {
    try {
        f();
    } catch (const std::exception&) {
        return;
    }
    throw std::runtime_error(label);
}
struct fixture {
    fs::path dir =
        fs::temp_directory_path() /
        ("hepcat-model-tests-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fixture() {
        if (!fs::create_directory(dir)) throw std::runtime_error("could not create model fixture");
    }
    ~fixture() {
        std::error_code error;
        fs::remove_all(dir, error);
    }
    void write(const std::string& name, const std::string& body) {
        std::ofstream f(dir / name);
        if (!(f << body)) throw std::runtime_error("could not write fixture");
    }
};
void amplitude_parts_test() {
    fixture files;
    files.write("vars1.mdl", "Name|Value|Comment\ng|2|coupling\n======\n");
    files.write("func1.mdl", "Name|Expression\n======\n");
    files.write("prtcls1.mdl", "h|h|h|25|0|0|0|1||h|h\ns|s|s|26|0|0|0|1||s|s\n======\n");
    const std::string base = "h|h|h||g|1\n";
    const std::string a = "h|h|h|h|h|h|1|Shared[g;-2;*:1,2]\n";
    const std::string b = "s|h|h|h|h|h|g|3\n";
    const std::string header = "P1|P2|P3|P4|P5|P6|Factor|Amplitude/Factor\n";
    const std::string end = "======\n";
    const std::string declaration = "AmplitudeParts 6 2 2\n";
    auto load = [&] { return model(files.dir, 1, "PartTest"); };
    files.write("amps1.mdl", base + a + b + end);
    const auto original = load();
    files.write("amps1.mdl", declaration + base + end);
    files.write("amps1.6.1.mdl", header + a + end);
    rejects(load, "missing amplitude part was silently read as zero");
    const model lower(files.dir, 1, "PartTest", 5);
    check(lower.vertices().size() == 1, "multiplicity cutoff required an unused amplitude part");
    files.write("amps1.6.2.mdl", header + b + end);
    const auto split = load();
    check(split.vertices().size() == 3, "lost an amplitude in a split table");
    for (const auto& v : original.vertices())
        check(original.retrieve_amplitude(v.legs).str() == split.retrieve_amplitude(v.legs).str(),
              "splitting a table changed the amplitude or its parameter scope");
    for (const std::string invalid : {"6 2", "2 2 2", "6 0 0", "-6 2 2", "6 +2 2",
                                      "6 2 3", "6 2 1", "6 2 2 extra", "6 2 2\nAmplitudeParts 06 1 1"}) {
        files.write("amps1.mdl", "AmplitudeParts " + invalid + "\n" + base + end);
        rejects(load, "invalid amplitude part declaration: " + invalid);
    }
    files.write("amps1.mdl", base + declaration + end);
    rejects(load, "accepted an amplitude part declaration after the first row");
    files.write("amps1.mdl", declaration + base + end);
    for (const auto& bad : {header + end, b, base + end, declaration + b + end}) {
        files.write("amps1.6.2.mdl", bad);
        rejects(load, "accepted an empty, truncated, wrong-multiplicity or nested part");
    }
}
// An EFT may give a spin-one field additional cubic interactions. Only the
// minimal one-derivative spinor monomial permits the mutual-frame shortcut.
void cubic_current_recognition() {
    fixture files;
    files.write("vars1.mdl", "Name | Value | Comment\ng | 1 | coupling\n======\n");
    files.write("func1.mdl", "Name | Expression\n======\n");
    files.write("prtcls1.mdl", "Vector|b.+|b.-|22|2|0|0|8||b|b\n======\n");
    auto corner = [&](const std::string& row, std::vector<int> slots) {
        files.write("amps1.mdl", "P1|P2|P3|P4|Factor|Amplitude/Factor\n" + row + "\n======\n");
        model input(files.dir,1);
        return generation::minimal_vector_corner(input, {0,std::move(slots)}, {1,2});
    };
    auto bare = corner("b.+|b.+|b.-||g|[12]^3/([23]*[31])",{1,2,-1});
    auto rearranged = corner("b.-|b.+|b.+||g|2*[23]^3/([12]*[13])",{-1,1,2});
    check(bare && !bare->angle && bare->first_slot == 0 && bare->second_slot == 1 && bare->normalization == 1 &&
          rearranged && rearranged->first_slot == 1 && rearranged->second_slot == 2 && rearranged->normalization == -2,
          "minimal vector sewing loses the signed coefficient on permuting the vertex slots");
    check(!corner("b.+|b.+|b.+||g|[12]*[23]*[31]",{1,2,-1}) &&
          !corner("b.+|b.+|b.-||g|MomProd[1,2]*[12]^3/([23]*[31])",{1,2,-1}),
          "minimal vector sewing accepted a higher-derivative coupling");
}

// Three distinct masses guard the mass opposite each bracket. Compare all
// coherent spin components with the original cubic on the exchanged pole.
void massive_cubic_recognition() {
    fixture files;
    files.write("vars1.mdl", "Name | Value | Comment\nma|3|mass\nmb|5|mass\nmc|7|mass\n======\n");
    files.write("func1.mdl", "Name | Expression\n======\n");
    files.write("prtcls1.mdl", "v|v|v|31|2|ma|0|1||v|v\nw|w|w|32|2|mb|0|1||w|w\n"
                              "x|x|x|33|2|mc|0|1||x|x\ny|y|y|34|2|mb|0|1||y|y\n"
                              "a|a|a|35|0|ma|0|1||a|a\ns|s|s|36|0|mc|0|1||s|s\n======\n");
    const std::string triangles = "mc*<12>*[23]*[31]+mc*[12]*<23>*<31>"
        "+ma*[12]*<23>*[31]+ma*<12>*[23]*<31>+mb*[12]*[23]*<31>+mb*<12>*<23>*[31]";
    files.write("amps1.mdl", "P1|P2|P3|P4|Factor|Amplitude/Factor\nv|w|x||1|" + triangles +
                             "\nx|y|a||1|<12>^2\nx|y|a|s|1|<12>^2\n======\n");
    model vertices(files.dir,1);
    Algebra a(&vertices.algebra());
    const auto& row = vertices.vertices().at(0);
    check(generation::massive_vector_cubic_factor(a,vertices,row) == a.integer(1),
          "failed to recognize the minimal cubic with three different masses");
    auto altered = row;
    altered.expression = a.mul({a.integer(-3),row.expression});
    check(generation::massive_vector_cubic_factor(a,vertices,altered) == a.integer(-3),
          "lost the scalar multiplying the complete spin polynomial");
    const auto terms = a.node(row.expression).args;
    altered.expression = a.add({row.expression,terms.front()});
    check(!generation::massive_vector_cubic_factor(a,vertices,altered),
          "changed relative cubic coupling incorrectly used the transverse current");
    // The opposite endpoint uses two open angle spinors in both tests.
    // Its spin sum is identical for the compact and cyclic continuations,
    // so any structural difference comes exclusively from the cubic.
    for (bool five_point : {false,true}) {
        std::vector<std::string> legs{"v","w","y","a"};
        if (five_point) legs.push_back("s");
        std::vector<Id> masses;
        for (const auto& name : legs) masses.push_back(a.parse(vertices.particle(name).mass));
        a.setKinematics(masses,{});
        const auto plans = generation::spinor_tree_plans(vertices,legs);
        check(plans.size() == 1, "expected a single three-vector exchange");
        const auto& plan = plans.front();
        const auto& edge = plan.terms.front().edges.at(0);
        const numerator_shell cut{edge.legs,vertices.particle(edge.particle_a).mass};
        const auto raw = generation::sew(a,vertices,legs,plan,false,true,true,false);
        const auto sewn = generation::sew(a,vertices,legs,plan,false,true,true,false,true);
        if (!five_point) {
            check(raw == sewn, "four-point sewing should retain the compact spinor triangles");
            continue;
        }
        check(raw != sewn, "five-point sewing did not exercise the cyclic continuation");
        const auto points = pole_fit::model_points(a,vertices,{raw,sewn},{931,953});
        bool nonzero = false;
        for (const auto& parameters : points) {
            const auto components = residue_components(a,cut,{raw,sewn},6167,parameters);
            check(components[0] == components[1], "three-vector cyclic sum changes the signed residue");
            nonzero |= std::any_of(components[0].begin(),components[0].end(),[](const auto& n){ return n != 0; });
        }
        check(nonzero, "zero-only three-vector comparison");
    }
}

// Six arbitrary scalar species, one allowed partition and no reference model.
void scalar_exchange_reconstruction() {
    fixture test;
    test.write("vars1.mdl", "Name | Value | Comment\nm | 2 | mass\ng | 0.3 | coupling\nk | 0.4 | contact coupling\n======\n");
    test.write("func1.mdl", "Name | Expression\n======\n");
    std::string particles;
    int pdg = 100;
    for (std::string name : {"a", "b", "c", "d", "e", "x"}) {
        particles += name + "|" + name + "|" + name + "|" + std::to_string(++pdg) + "|0|m|0|1||" + name + "|" +
                     name + "\n";
    }
    test.write("prtcls1.mdl", particles + "======\n");
    const std::string vertices = "a|b|x||g*m|1\nx|c|d|e|g|1\n";
    test.write("amps1.mdl", "Amplitudes [PhysicalPolesOnly]\n" + vertices + "======\n");
    model lower(test.dir, 1, "ScalarTest");
    check(lower.requires_physical_poles(), "strict pole policy was lost on model read");
    const std::vector<std::string> legs{"a", "b", "c", "d", "e"};
    amplitude process(legs, lower, lower);
    construct_options options;
    options.workers = 1;
    options.ordered_transverse_reconstruction = true;
    options.validation.seed = 87653;
    auto exchange = process.construct(options);
    check(exchange.str() != "0" && process.diagrams().empty() &&
              process.last_construction().validation.passed() &&
              process.last_factorization().retained_updates == 1 && process.last_high_energy().bound == -1,
          "model-driven scalar exchange from a single sewn residue");

    check(lower.nonphysical_denominators(legs, exchange).empty(), "valid scalar exchange pole rejected");
    const std::vector<std::string> masses(5, lower.particle("a").mass);
    auto audit = [&](std::string body) {
        return lower.nonphysical_denominators(legs, amp_expression(body, masses));
    };
    auto pole = [](std::string labels, std::string mass) {
        return "PropDen[Mom[Multiparticle[" + labels + "]]," + mass + "]";
    };
    const auto good = pole("1,2", masses.front()), other = pole("1,3", masses.front());
    check(audit("Power[" + pole("3,4,5", masses.front()) + ",-1]").empty(),
          "complementary physical pole rejected");
    check(audit("Power[" + pole("1,2","0") + ",-1]").size() == 1, "incorrect internal mass accepted");
    check(audit("Power[Times[" + good + "," + other + "],-1]").size() == 1,
          "unphysical factor in a product accepted");
    check(!audit("Power[Plus[" + good + "," + other + "],-1]").empty(),
          "shifted denominator accepted as a physical channel");

    // These models have the same pole and residue. Only the second model
    // contains the independent local coupling k. Compare both signed results
    // with their analytic answers, letting m, g and k vary on the test charts.
    const std::string g = "ModelParameter[\"g\",\"ScalarTest\",\"Real\"]";
    const std::string k = "ModelParameter[\"k\",\"ScalarTest\",\"Real\"]";
    const std::string expected_exchange =
        "Times[-1,Power[" + g + ",2]," + masses.front() + ",Power[" + good + ",-1]]";
    auto check_sewing = [&](const model& vertices_model, const std::string& expected, int energy_bound) {
        // This check explicitly supplies a complete lower contact to the
        // legacy channel method, independent of direct elementary sewing.
        amplitude candidate(legs, vertices_model, lower.without_sewing_flags());
        construct_options direct;
        direct.workers = 1;
        direct.method = reconstruction_method::sewing;
        direct.high_energy.energy_bound = energy_bound;
        direct.validation.energy_bound = energy_bound;
        direct.validation.seed = 87653;
        const auto& result = candidate.construct(direct);
        identity_check_options signed_check;
        signed_check.seed = 67177;
        signed_check.samples = 8;
        const auto signed_result = result.check_identity(amp_expression(expected, masses), signed_check);
        check(candidate.last_construction().final_method == reconstruction_method::sewing &&
                  candidate.last_construction().validation.passed() && signed_result.passed() &&
                  signed_result.compared == signed_check.samples,
              "forced scalar sewing disagrees with exchange or independent local term");
    };
    check_sewing(lower, expected_exchange, -1);

    test.write("amps1.mdl", vertices + "a|b|c|d|e|k|1\n======\n");
    model with_contact(test.dir, 1, "ScalarTest");
    // The five-scalar local operator scales as E^0, as specified by the model.
    check_sewing(with_contact, "Plus[" + expected_exchange + "," + k + "]", 0);
    amplitude contact(legs, with_contact, lower);
    try {
        contact.construct(options);
    } catch (const residue_unsupported &e) {
        check(std::string(e.what()).find("contact") != std::string::npos, "wrong boundary diagnostic");
        return;
    }
    throw std::runtime_error("a five-scalar elementary contact cannot be inferred from residues");
}
// A scalar chain with physical poles in legs 12 and 45. The lower row on
// the first cut contains a term proportional to the virtuality of its open
// scalar. It is zero for that lower *on-shell* amplitude, yet continuing it
// changes the parent's other residue. Trying the other cut removes it.
void competing_scalar_cuts() {
    fixture files;
    files.write("vars1.mdl", "Name|Value|Comment\nm|2|mass\n======\n");
    files.write("func1.mdl", "Name|Expression\n======\n");
    std::string particles;
    int pdg = 100;
    for (std::string leg : {"a","b","c","d","e","x","y"})
        particles += leg+"|"+leg+"|"+leg+"|"+std::to_string(++pdg)+"|0|m|0|1||"+leg+"|"+leg+"\n";
    files.write("prtcls1.mdl",particles+"======\n");
    const std::string cubics = "a|b|x||1|1\nx|c|y||1|1\ny|d|e||1|1\n";
    files.write("amps1.mdl","Amplitudes\n"+cubics+"======\n");
    model vertices(files.dir,1,"Overlap");
    files.write("amps1.mdl","Amplitudes\n"+cubics+
        "x|c|d|e|-1|(1+(2*MomProd[1,2]+2*m^2-s34)/m^2)/(s34-m^2)\n"
        "a|b|c|y|-1|1/(s12-m^2)\n======\n");
    model lower(files.dir,1,"Overlap");
    amplitude process({"a","b","c","d","e"},vertices,lower.without_sewing_flags());
    construct_options options;
    options.workers = 1;
    options.method = reconstruction_method::sewing;
    const auto& result = process.construct(options);
    const auto& mass = lower.particle("a").mass;
    const std::string expected = "Times[Power[PropDen[Mom[Multiparticle[1,2]],"+mass+
        "],-1],Power[PropDen[Mom[Multiparticle[4,5]],"+mass+"],-1]]";
    identity_check_options probe;
    probe.seed = 10333;
    probe.samples = 16;
    const auto signed_result = result.check_identity(amp_expression(expected,process.external_masses()),probe);
    check(process.last_factorization().route == "ModelBlockSewing/SpinContractionOrder" &&
          process.last_construction().validation.passed() && signed_result.passed() &&
          signed_result.compared == probe.samples,"alternative complete cut lost a physical pole or its sign");
}
// Four distinct scalars and two different external vectors. One or both
// internal helicities survive. P = p1+p2+p3, and the second state sews to
// [3|p1 P p4|6>^2. The whole exchange must occur once, with its signed pole.
void complete_null_exchange() {
    fixture files;
    files.write("vars1.mdl", "Name|Value|Comment\n======\n");
    files.write("func1.mdl", "Name|Expression\n======\n");
    std::string particles;
    int pdg = 200;
    for (std::string leg : {"a","b","c","d"})
        particles += leg+"|"+leg+"|"+leg+"|"+std::to_string(++pdg)+"|0|0|0|1||"+leg+"|"+leg+"\n";
    for (std::string leg : {"v","w","x"})
        particles += leg+"|"+leg+".+|"+leg+".-|"+std::to_string(++pdg)+"|2|0|0|1||"+leg+"|"+leg+"\n";
    files.write("prtcls1.mdl",particles+"======\n");
    for (bool both : {false,true}) {
        std::string rows = "a|b|v.+|x.+|1|[34]^2\nc|d|w.-|x.-|1|<34>^2\n";
        if (both) rows += "a|b|v.+|x.-|1|[314>^2\nc|d|w.-|x.+|1|<314]^2\n";
        files.write("amps1.mdl","Amplitudes [PhysicalPolesOnly]\n"+rows+"======\n");
        model inputs(files.dir,1);
        amplitude process({"a","b","v.+","c","d","w.-"},inputs,inputs);
        construct_options opts;
        opts.workers = 1;
        opts.method = reconstruction_method::sewing;
        opts.high_energy.energy_bound = both ? 6 : 2;
        const auto& result = process.construct(opts);
        Algebra a;
        a.setKinematics(std::vector<Id>(6,a.integer(0)),{});
        const auto expression = both ? "-([3,(1+2+3),6>^2+[3,1,(1+2+3),4,6>^2)/s123"
                                     : "-[3,(1+2+3),6>^2/s123";
        const auto expected = model_detail::parse_expression(a,expression,a.atom("test"),std::vector<bool>(6,false));
        identity_check_options probe;
        probe.seed = 33857;
        probe.samples = 16;
        auto signed_result = result.check_identity(amp_expression(a,expected,process.external_masses()),probe);
        check(process.last_factorization().route == "ModelBlockSewing/MasslessVectorBlocks" &&
              process.last_construction().sewing_block_products == 1 &&
              process.last_construction().sewing_elementary_trees == 0 &&
              process.last_construction().validation.passed() && signed_result.passed() &&
              signed_result.compared == probe.samples,"incorrect signed complete massless-vector exchange");
    }
}

// Exercise both exclusions in the massless zero theorem. A nonzero cut
// gives a genuine pole, and an allowed independent contact survives even
// with an empty inventory of lower amplitudes.
void massless_locality_controls() {
    fixture files;
    files.write("vars1.mdl", "Name|Value|Comment\n======\n");
    files.write("func1.mdl", "Name|Expression\n======\n");
    std::string particles;
    int pdg = 100;
    for (std::string n : {"a","b","c","d","e","x"})
        particles += n+"|"+n+"|"+n+"|"+std::to_string(++pdg)+"|0|0|0|1||"+n+"|"+n+"\n";
    files.write("prtcls1.mdl", particles+"======\n");
    const std::vector<std::string> legs{"a","b","c","d","e"};
    for (bool contact : {false,true}) {
        const std::string rows = contact ? "a|b|c|d|e|1|1\n" : "a|b|x||1|1\nx|c|d|e|1|1\n";
        files.write("amps1.mdl", "Amplitudes [PhysicalPolesOnly]\n"+rows+"======\n");
        const model inputs(files.dir,1);
        // The assertion below inspects the generated lower products.
        // Select that route explicitly, even for a purely scalar table.
        amplitude process(legs,inputs,inputs.without_sewing_flags());
        construct_options options;
        options.method = reconstruction_method::sewing;
        options.workers = 1;
        options.high_energy.energy_bound = contact ? 0 : -1;
        options.validation.points = 10000;
        const auto& result = process.construct(options);
        check(result.str() != "0" && (!contact || result.str() == "1") &&
              process.factorization_products().empty() == contact &&
              process.last_factorization().route != "VanishingResiduesAndLocality" &&
              process.last_construction().validation.passed(), "massless exchange or contact was lost");
    }
}

// The dependent coupling K=2g identifies the same double-pole residue from
// either side. The four initial points per cut cannot determine this polynomial
// because the mass and therefore the kinematics stay fixed as g varies.
void model_constrained_residue_fit() {
    fixture test;
    test.write("vars1.mdl", "Name|Value|Comment\ng|0.1|coupling\n======\n");
    test.write("func1.mdl", "Name|Expression\nm|2\nK|2*g\n======\n");
    std::string particles;
    int pdg = 100;
    for (std::string leg : {"a", "b", "c", "d", "e", "f", "x"})
        particles += leg + "|" + leg + "|" + leg + "|" + std::to_string(++pdg) +
                     "|0|m|0|1||" + leg + "|" + leg + "\n";
    test.write("prtcls1.mdl", particles + "======\n");
    test.write("amps1.mdl", "Amplitudes\nx|x|x|g|1\n======\n");
    model lower(test.dir, 1, "FitTest");
    amplitude process({"a","b","c","d","e","f"}, lower, lower);
    process.generate_diagrams(1);
    process.generate_factorization_products(1);

    Algebra arena;
    const auto mass = lower.particle("a").mass;
    const auto g = arena.parse("ModelParameter[\"g\",\"FitTest\",\"Real\"]");
    const auto k = arena.parse("ModelParameter[\"K\",\"FitTest\",\"Real\"]");
    const auto cut12 = arena.parse("PropDen[Mom[Multiparticle[1,2]]," + mass + "]");
    const auto cut34 = arena.parse("PropDen[Mom[Multiparticle[3,4]]," + mass + "]");
    const auto poles = arena.mul({arena.pow(cut12,-1), arena.pow(cut34,-1)});
    const auto invariant = arena.parse("MomProd[1,3]");
    const auto regular = arena.parse("MomProd[1,5]");

    factorization_options options;
    options.workers = 1;
    std::vector<Id> numerator;
    for (int degree = 0; degree < 10; ++degree) {
        const auto monomial = arena.pow(invariant, degree);
        numerator.push_back(arena.mul({arena.integer(2 * degree + 1), monomial}));
        options.correction_basis.push_back(arena.format(arena.mul({g, poles, monomial})));
    }
    const auto polynomial = arena.mul({poles, arena.add(numerator)});
    const auto expected = arena.mul({g, polynomial});
    // The extra piece in each sewing is regular on its own cut but singular
    // on the other. Neither individual sewing gives the full amplitude.
    auto product = [&](Id residue, Id other) {
        auto root = arena.add({residue, arena.mul({regular, arena.pow(other,-1)})});
        return arena.format(arena.mul({arena.integer(-1), root}));
    };
    process.add_prepared_factorization_product(product(expected, cut34), {{1,2},mass});
    process.add_prepared_factorization_product(
        product(arena.mul({arena.exact(mpq_class(1,2)), k, polynomial}), cut12), {{3,4},mass});
    const auto& result = process.complete_factorization(options);
    check(process.last_factorization().route == "ModelConstrainedChannels",
          "discarded a consistent underdetermined model-constrained residue fit");
    identity_check_options probe;
    probe.seed = 939;
    probe.parameters = {{arena.format(g),"3"}, {arena.format(k),"6"}, {mass,"2"}};
    const auto check_result = result.check_identity(amp_expression(arena, expected, process.external_masses()), probe);
    check(check_result.status == identity_check_status::agrees_on_samples && check_result.compared == probe.samples,
          "reconstructed numerator differs away from the two fitting cuts");
}

void fixture_tests() {
    fixture test;
    test.write("vars1.mdl",
               "Name | Value | Comment\nmass | .05e+1 | pole mass\ng | -2*^-1 | coupling\n======\n");
    test.write(
        "func1.mdl",
        "Name | Expression\ny | 2*g^2 % ordinary arithmetic\nw | initQCD5(g,g,g,g)\na | b\nb | a\n======\n");
    test.write("prtcls1.mdl", "Fermion | q | Q | 1 | 1 | mass | 0 | 1 | | q | Q\n"
                              "Photon | A.+ | A.- | 22 | 2 | 0 | 0 | 1 | | A | A\n======\n");
    test.write("amps1.mdl", "P1 | P2 | P3 | P4 | Factor | Amplitude/Factor\n"
                            "% note | q | Q | | 0 | ???\nq | Q | A.+ | | -Sqrt[2]*g | x12<12>\n"
                            "P1 | P2 | P3 | P4 | P5 | Factor | Amplitude/Factor\n"
                            "q | Q | A.+ | A.+ | A.- | 2g^2 | <135]/(s13-mass^2)\n======\n");
    model m(test.dir, 1);
    check(m.particle("Q").spin2 == 1 && m.antiparticle("Q") == "q" && m.antiparticle("A.+") == "A.-",
          "particle lookup");
    check(m.vertices().size() == 2 && m.vertices()[1].legs.size() == 5,
          "variable-width vertex sections and comment handling");
    check(m.algebra().format(m.variables()[0].definition) == "Rational[1,2]" &&
              m.algebra().format(m.variables()[1].definition) == "Rational[-1,5]",
          "exact decimals");
    check(m.functions()[0].comment == "ordinary arithmetic", "function comment");
    auto param = [&](std::string n) {
        return "ModelParameter[\"" + n + "\",\"" + m.parameter_scope() + "\",\"Real\"]";
    };
    const auto ps = m.high_energy_parameter_points({param("g"), param("y")});
    check(ps.size() == 3 && ps[0] != ps[1], "independent high-energy model points");
    Algebra numeric;
    for (const auto& p : ps) {
        mpq_class g, y;
        check(numeric.number(numeric.parse(p[0].second), g) &&
                  numeric.number(numeric.parse(p[1].second), y) && y == 2 * g * g,
              "derived parameter preserved at sample");
    }
    const auto probes = m.parameter_probes({param("g"), param("y")}, 29);
    check(probes.size() == 2 && probes.front() != probes.back(), "one probe for one independent input");
    for (const auto& point : probes) {
        mpq_class g, y;
        check(numeric.number(numeric.parse(point[0].second), g) && numeric.number(numeric.parse(point[1].second), y)
                  && y == 2 * g * g, "derived coupling follows the perturbed input");
    }
    rejects([&] { m.high_energy_parameter_points({param("unknown")}); }, "undeclared parameter accepted");
    rejects([&] { m.high_energy_parameter_points({param("a")}); }, "cyclic definition accepted");
    rejects([&] { m.high_energy_parameter_points({param("w")}); },
            "external parameter function treated as a free number");
    check(m.high_energy_parameter_points({"ModelParameter[\"g\",\"other\",\"Real\"]"}).empty(),
          "foreign model parameter adopted");
    check(model(test.dir / ".", 1).parameter_scope() == m.parameter_scope(), "equivalent path scopes");
    const std::vector<std::string> ordered{"q","Q","A.+","A.+","A.-"};
    const model lower(test.dir, 1, {}, 4);
    check(lower.parameter_scope() == m.parameter_scope(), "multiplicity cutoff changed parameter scope");
    for (const auto& row : lower.vertices()) check(row.legs.size() <= 4, "oversized row was loaded");
    rejects([&] { lower.retrieve_amplitude(ordered); }, "unloaded row was silently returned as zero");
    const model through_five(test.dir, 1, {}, 5);
    auto exact = m.retrieve_amplitude(ordered);
    check(through_five.retrieve_amplitude(ordered).str() == exact.str(), "multiplicity cutoff changed stored amplitude");
    Algebra a(&m.algebra());
    check(exact.str() == a.format(a.mul({m.vertices()[1].factor, m.vertices()[1].expression})),
          "exact catalog lookup omitted the factor or modified the row");
    const std::vector<std::string> permuted{"A.+","A.-","Q","A.+","q"};
    auto moved = m.retrieve_amplitude(permuted);
    test.write("amps1.mdl", "A.+|A.-|Q|A.+|q|2g^2|<512]/(s15-mass^2)\n======\n");
    auto oracle = model(test.dir, 1, m.parameter_scope()).retrieve_amplitude(permuted);
    check(moved.str() == oracle.str() && moved.particle_count() == 5,
          "permuted lookup changed the momentum order, masses, or repeated photon slots");
    const auto absent = m.retrieve_amplitude({"q","Q","A.-"});
    const amp_expression zero("0", {m.particle("q").mass, m.particle("Q").mass, "0"});
    check(absent.str() == "0" && absent.mathematica() == zero.mathematica(),
          "an absent helicity must return zero with its external masses");
    test.write("amps1.mdl", "q|Q|A.+||1|0\nQ|q|A.+||1|3\n======\n");
    model alternatives(test.dir, 1);
    check(alternatives.retrieve_amplitude({"q","Q","A.+"}).str() == "0", "stored zero lost");
    check(alternatives.retrieve_amplitude({"Q","q","A.+"}).str() == "3", "exact row lost priority");
    rejects([&] { alternatives.retrieve_amplitude({"A.+","q","Q"}); }, "ambiguous lookup accepted");
    // Typed external indices move with their particle. The spin slot, scalar
    // factor and summed color index each use integers with a different meaning.
    test.write("amps1.mdl",
        "q|Q|A.+||1|ColorGenerator[ColorIndex[1],ColorIndex[2],ColorInternalIndex[1,8]]"
        "*SpinorChain[Spinor[\"Spin\",\"Angle\",1,VectorSpinIndex[1,2]],Spinor[\"Spin\",\"Angle\",2]]\n======\n");
    model indexed(test.dir, 1, m.parameter_scope());
    auto with_indices = indexed.retrieve_amplitude({"A.+","q","Q"});
    test.write("amps1.mdl",
        "A.+|q|Q||1|ColorGenerator[ColorIndex[2],ColorIndex[3],ColorInternalIndex[1,8]]"
        "*SpinorChain[Spinor[\"Spin\",\"Angle\",2,VectorSpinIndex[2,2]],Spinor[\"Spin\",\"Angle\",3]]\n======\n");
    auto expected_indices = model(test.dir, 1, m.parameter_scope()).retrieve_amplitude({"A.+","q","Q"});
    check(with_indices.str() == expected_indices.str(), "indexed color or spin slot changed meaning");
    auto original_scope = m.parameter_scope();
    test.write("func1.mdl", "Name | Expression\ny | 3*g^2\n======\n");
    check(model(test.dir, 1).parameter_scope() != original_scope,
          "changed definition reused a parameter scope");
    test.write("amps1.mdl", "q|Q|A.+||1|Shared[<13>;g;*:1,2;+:3,3;2;^:4,5]\n"
                            "q|Q|A.-||1|(2*g*<13>)^2\n======\n");
    const model shared(test.dir, 1);
    check(shared.vertices()[0].expression == shared.vertices()[1].expression,
          "shared model expression differs from ordinary model algebra");
    // Ordinary spinors, polarization endpoints and sums of momenta must keep
    // their distinct symbolic meanings when a readable model is loaded.
    test.write("amps1.mdl",
        "q|Q|A.+||1|<1,(2+3),p3]/(s123-mass^2)\n"
        "q|Q|A.-||1|SpinorChain[Spinor[\"Spin\",\"Angle\",1],Mom[Multiparticle[2,3]],"
        "Spinor[\"Polarization\",\"Square\",3]]/PropDen[Mom[Multiparticle[1,2,3]],mass]\n"
        "q|Q|A.+||1|LegOrbit[-1.2;A3=3@2;1;<1,p3>]\n"
        "q|Q|A.+||1|LegOrbit[-1.2;A3=3@2;1;Shared[SpinorChain[Spinor[\"Spin\",\"Angle\",1],"
        "Spinor[\"Polarization\",\"Angle\",3]]]]\n======\n");
    const model readable(test.dir, 1);
    check(readable.vertices()[0].expression == readable.vertices()[1].expression,
          "compact summed momentum, propagator or polarization changed");
    check(readable.vertices()[2].expression == readable.vertices()[3].expression,
          "ordinary permutation seed differs from its shared expression");
    test.write("amps1.mdl", "q|Q|A.+||1|[p3,(p1+p2),s1>\n"
                            "q|Q|A.-||1|SpinorChain[Spinor[\"Polarization\",\"Square\",3],"
                            "Mom[1]+Mom[2],Spinor[\"Spin\",\"Angle\",1]]\n======\n");
    const model momentum_sum(test.dir, 1);
    check(momentum_sum.vertices()[0].expression == momentum_sum.vertices()[1].expression,
          "explicit sum of momenta changed structure");
    for (const std::string bad : {"<p1,2,p4]", "<1,(2+4),3]", "<1,(2+3)]", "<1,h2,3]"}) {
        test.write("amps1.mdl", "q|Q|A.+||1|" + bad + "\n======\n");
        rejects([&] { model invalid(test.dir, 1); }, "invalid spinor bracket accepted: " + bad);
    }
    // Permute the external legs first. Their reference is fixed in the
    // physical process, even if it also occurs in the alternating group.
    test.write("amps1.mdl",
        "q|Q|A.+||1|LegOrbit[-1.2;A3=3@2;1;Shared[SpinorChain[Spinor[\"Spin\",\"Angle\",1],"
        "Spinor[\"Polarization\",\"Angle\",3]]]]\n"
        "q|Q|A.-||1|<223]-<123]\n======\n");
    const model orbit(test.dir, 1);
    check(orbit.retrieve_amplitude({"q","Q","A.+"}).str() ==
          orbit.retrieve_amplitude({"q","Q","A.-"}).str(), "external-spinor orbit projection or exchange sign");
    test.write("amps1.mdl",
        "q|Q|A.+||1|LegOrbit[-1.2;-;1;Shared[MomProd[1,Multiparticle[2,3]]]]\n"
        "q|Q|A.-||1|MomProd[1,Multiparticle[2,3]]-MomProd[2,Multiparticle[1,3]]\n======\n");
    const model dot_products(test.dir, 1);
    check(dot_products.retrieve_amplitude({"q","Q","A.+"}).str() ==
          dot_products.retrieve_amplitude({"q","Q","A.-"}).str(), "momentum products in a fermion permutation sum");
    for (const std::string bad : {"LegOrbit[-1.2,+2.3;-;1;Shared[1]]",
             "LegOrbit[-;A1=3;1;Shared[1]]", "LegOrbit[+4;-;1;Shared[1]]"}) {
        test.write("amps1.mdl", "q|Q|A.+||1|" + bad + "\n======\n");
        rejects([&] { model invalid(test.dir, 1); }, "invalid permutation sum accepted");
    }
    for (const std::string bad : {"Shared[1;+:1,2]", "Shared[1;*:0,1]", "Shared[1;?:1,1]",
                                  "Shared[1;^:1,1,1]", "Shared[1;;1]", "Shared[1;]", "Shared[]"}) {
        test.write("amps1.mdl", "q|Q|A.+||1|" + bad + "\n======\n");
        rejects([&] { model invalid(test.dir, 1); }, "accepted invalid model expression " + bad);
    }
    test.write("amps1.mdl", "q|Q|A.+||1|<19>\n======\n");
    rejects([&] { model bad(test.dir, 1); }, "invalid compact spinor slot accepted");
    test.write("amps1.mdl", "q|Q|A.+||1|Run[123]\n======\n");
    rejects([&] { model bad(test.dir, 1); }, "unrecognized expression accepted");
    test.write("amps1.mdl", "q|Q|A.+||1|<12>\n");
    rejects([&] { model bad(test.dir, 1); }, "missing terminator accepted");

    test.write("vars2.mdl", "g|2|coupling\n");
    test.write("func2.mdl", "Name|Expression\n");
    test.write("prtcls2.mdl", "scalar|h|h|25|0|0|0|1||h|h\n");
    auto feynman_term = [&](const std::string& e) {
        test.write("lgrng2.mdl", "h|h|h||1|" + e + "\n");
        return model(test.dir, 2);
    };
    auto derivative = feynman_term("(p1.p2)^2");
    check(derivative.vertices().size() == 1, "contracted scalar-product power");
    for (auto invalid : {"1/G(p1)", "sqrt(p1.p2)", "2^G(p1)"})
        rejects([&] { feynman_term(invalid); }, "non-scalar Dirac operation accepted");

}
void check_readable_model_source(const fs::path& path) {
    std::ifstream input(path);
    check(input.is_open(), "Could not open model source " + path.string());
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        if (line.find('|') == std::string::npos) continue;
        for (const char* spelling : {"Shared[", "SpinorChain["}) {
            if (line.find(spelling) != std::string::npos)
                throw std::runtime_error(path.string() + ":" + std::to_string(line_number) +
                                         " uses internal notation " + spelling);
        }
    }
    check(!input.bad(), "Could not read model source " + path.string());
}

void repository_tests(const fs::path& repo) {
    auto dir = repo / "models";
    std::vector<model> models;
    check_readable_model_source(repo / "tests/reference-models/qed-sewing/amps3.mdl");
    for (unsigned i = 1; i <= 5; ++i) {
        check_readable_model_source(dir / ("amps" + std::to_string(i) + ".mdl"));
        models.emplace_back(dir, i);
    }
    check(models[0].parameter_scope() == models[1].parameter_scope() &&
              models[2].parameter_scope() == models[3].parameter_scope() &&
              models[3].parameter_scope() == models[4].parameter_scope() &&
              models[0].parameter_scope() != models[2].parameter_scope(),
          "shared and isolated model definitions");
    for (const auto& m : models)
        check(!m.is_feynman() && !m.vertices().empty(), "constructive model load");
    const auto& sm = models.front();
    const auto& lower = models[1];
    check(!lower.requires_physical_poles() && lower.prefers_physical_poles() &&
          !models[4].prefers_physical_poles() && !models[4].requires_physical_poles(),
          "SM and QED catalog pole policies");
    const amplitude_form_size mixed{100, 50, false};
    check(amplitude_form_size{200, 300, true}.preferred_to(mixed), "physical form at the complexity limit");
    check(mixed.preferred_to({201, 50, true}), "compact alternative above the complexity limit");
    check(amplitude_form_size{99, 70, false}.preferred_to(mixed) &&
          amplitude_form_size{100, 49, false}.preferred_to(mixed) &&
          !mixed.preferred_to(mixed), "equal pole content uses complexity then leaves");
    const std::vector<std::string> radiative{"u","D","A.+","A.-","W-"};
    std::vector<std::string> radiative_masses;
    for (const auto& name : radiative) radiative_masses.push_back(lower.particle(name).mass);
    const std::string square3 = "Spinor[\"Helicity\",\"Square\",3]";
    const std::string angle3 = "Spinor[\"Helicity\",\"Angle\",3]";
    const std::string angle4 = "Spinor[\"Helicity\",\"Angle\",4]";
    auto physical = [&](const std::string& denominator) {
        return lower.nonphysical_denominators(radiative, amp_expression("Power[" + denominator + ",-1]", radiative_masses)).empty();
    };
    check(!physical("SpinorChain[" + angle3 + "," + angle4 + "]"), "photon pair accepted without an exchange");
    check(physical("SpinorChain[" + square3 + ",Mom[1]," + angle3 + "]"), "massive radiation pole rejected");
    check(!physical("SpinorChain[" + square3 + ",Mom[1]," + angle4 + "]"), "mixed sandwich accepted");
    check(!physical("UnknownMomentumFunction[3,4]"), "unclassified denominator treated as a parameter");
    const std::vector<std::string> gluons{"G.+","G.-","G.+","G.-"};
    check(lower.nonphysical_denominators(gluons, amp_expression(
        "Power[SpinorChain[" + angle3 + "," + angle4 + "],-1]", {"0","0","0","0"})).empty(),
          "physical massless collinear pole rejected");
    std::vector<std::string> active;
    for (auto table : {&sm.variables(), &sm.functions()})
        for (const auto& p : *table)
            if (p.name == "MW" || p.name == "MZ" || p.name == "SW" || p.name == "CW")
                active.push_back(sm.algebra().format(p.symbol));
    check(active.size() == 4, "electroweak parameters");
    for (const auto& point : sm.high_energy_parameter_points(active)) {
        Algebra a;
        std::map<std::string, mpq_class> values;
        for (const auto& binding : point) {
            auto param = a.node(a.parse(binding.first));
            mpq_class v;
            check(a.number(a.parse(binding.second), v), "non-rational electroweak binding");
            values.emplace(a.node(param.args.front()).head, v);
        }
        auto sw = values.at("\"SW\""), cw = values.at("\"CW\"");
        check(sw * sw + cw * cw == 1 && values.at("\"MW\"") == values.at("\"MZ\"") * cw,
              "electroweak model identity");
    }
    std::vector<std::string> masses;
    for (const auto& v : sm.variables())
        if (v.name == "Mtp" || v.name == "Mh") masses.push_back(sm.algebra().format(v.symbol));
    check(masses.size() == 2, "mass-ratio test inputs");
    std::set<mpq_class> mass_ratios;
    Algebra numeric;
    for (unsigned first = 1; first < 22; first += 3)
        for (const auto& row : sm.high_energy_parameter_points(masses, first)) {
            mpq_class x, y;
            check(numeric.number(numeric.parse(row[0].second), x) &&
                  numeric.number(numeric.parse(row[1].second), y), "exact mass ratio");
            mass_ratios.insert(x / y);
        }
    check(mass_ratios.size() > 3, "independent masses confined to three ratios");
    const auto mass_probes = sm.parameter_probes(masses, 5381);
    check(mass_probes.size() == 3, "missing single-mass probe");
    std::set<std::size_t> varied;
    for (std::size_t i = 1; i < mass_probes.size(); ++i) {
        std::size_t changes = 0;
        for (std::size_t j = 0; j < masses.size(); ++j)
            if (mass_probes[i][j] != mass_probes[0][j]) {
                ++changes;
                varied.insert(j);
            }
        check(changes == 1, "probe must change exactly one independent mass");
    }
    check(varied.size() == masses.size(), "each independent mass must be probed");
    auto ch = repo / "tests" / "reference-models" / "calchep";
    model ew(ch, 1);
    model qed(ch, 2);
    rejects([&] { qed.retrieve_amplitude({"e","E","A"}); }, "Feynman vertex returned as a catalog row");
    check(ew.is_feynman() && qed.is_feynman() && qed.vertices().size() == 1, "Feynman model detection");
    check(ew.particle("G.t").auxiliary == "T" && ew.particle("G.t").spin2 == 4 &&
              ew.antiparticle("G.t") == "G.t",
          "implicit contact auxiliary");
    check(qed.algebra().format(qed.vertices()[0].expression) ==
              "ConstructiveDiagrams`DiracWord[ConstructiveDiagrams`DiracGamma[ConstructiveDiagrams`"
              "LorentzIndex[3]]]",
          "ordered gamma matrix vertex");
}
} // namespace
int main(int argc, char** argv) {
    try {
        // The licensed model_reader_oracle.wls compares these exact expressions
        // against Mathematica using the model's existing parameter scope.
        if (argc == 6 && std::string(argv[1]) == "--export") {
            model m(argv[2], std::stoul(argv[3]), argv[4]);
            std::ofstream out(argv[5]);
            for (const auto& v : m.vertices()) {
                for (const auto& l : v.legs)
                    out << l << " ";
                out << '\t' << m.algebra().format(v.factor) << '\t' << m.algebra().format(v.expression)
                    << '\n';
            }
            if (!out) throw std::runtime_error("cannot export oracle comparison");
            return 0;
        }
        fixture_tests();
        amplitude_parts_test();
        cubic_current_recognition();
        massive_cubic_recognition();
        massless_locality_controls();
        scalar_exchange_reconstruction();
        competing_scalar_cuts();
        complete_null_exchange();
        model_constrained_residue_fit();
        auto env = std::getenv("HEPCAT_ROOT");
        repository_tests(env ? fs::path(env) : fs::path(__FILE__).parent_path().parent_path());
        std::cout << "Native model tests passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
