// Run with the HEPCAT repository root and a parent for the temporary toy model.
// No generated inputs or saved construction results are needed.
#include "hepcat.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat;
namespace fs = std::filesystem;
using legs = std::vector<std::string>;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

std::string label(const legs& p) {
    std::string text;
    for (const auto& leg : p) text += (text.empty() ? "" : ",") + leg;
    return text;
}

struct scratch {
    fs::path dir;
    explicit scratch(const fs::path& parent) {
        fs::create_directories(parent);
        dir = parent / ("one-vertex-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        require(fs::create_directory(dir), "Could not create temporary model directory");
    }
    ~scratch() {
        std::error_code ignored;
        fs::remove_all(dir, ignored);
    }
};

amp_expression sew(const sewing_model& input, const legs& p) {
    std::size_t trees = 0;
    auto expr = generation::sew_matched_trees(input.blocks, p, trees);
    require(trees != 0, "Missing trees for " + label(p));
    return expr;
}

void compare(const amp_expression& candidate, const amp_expression& control,
             const legs& p, bool want_equal = true) {
    identity_check_options opt;
    opt.seed = 630117;
    opt.samples = 12;
    const auto row = candidate.check_identity(control, opt);
    const bool ok = want_equal ? row.passed() && row.compared == opt.samples :
                                 row.status == identity_check_status::mismatch;
    require(ok, "Signed check for " + label(p) + " at seed " +
                std::to_string(row.failing_sample.value_or(row.seed)) + " " + row.detail);
}

// The cubic coefficient, the scalar self-couplings and the masses vary
// independently. In particular, no weak mixing or Higgs-potential relation
// can be used to reconstruct a missing coupling.
model toy(const fs::path& dir, unsigned number, const std::string& f,
          const std::string& quartic, const std::string& word = "<12>*[12]",
          const std::string& extra = "") {
    const auto write = [&](const std::string& name, const std::string& rows) {
        std::ofstream out(dir / (name + std::to_string(number) + ".mdl"));
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "Neutral\n" << rows << "======\n";
    };
    write("vars", "MS|3|scalar mass\nMY|5|vector mass\ng|2|mixed\nc|7|cubic\nd|11|quartic\n");
    write("func", "");
    write("prtcls", "Scalar|rho|rho|401|0|MS|0|1||r|r\nVector|Y|Y|402|2|MY|0|1||Y|Y\n");
    write("amps", "Y|Y|rho||" + f + "|" + word + "\n"
                  "rho|rho|rho||c|1\n"
                  "rho|rho|rho|rho|" + quartic + "|1\n" + extra);
    return model(dir, number, "Neutral");
}

void check_toy(const fs::path& dir) {
    const legs two{"rho", "rho", "Y", "Y"}, four(4, "rho");
    const auto elementary = toy(dir, 1, "2*g", "d");
    const auto a = make_sewing_model(elementary);
    const auto b = make_sewing_model(toy(dir, 2, "-3*g", "d"));
    const auto shifted = make_sewing_model(toy(dir, 3, "2*g", "5*d"));
    for (const auto* input : {&a, &b, &shifted})
        require(input->inputs == std::vector<legs>{four}, "Unexpected neutral sewing inputs");

    // Independent closed expressions in the diagonal convention. The
    // coefficient of <34>[34] in the regular part must be -f^2/2.
    const auto reference = [&](const std::string& f, const std::string& quartic) {
        std::ofstream out(dir / "amps4.mdl");
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "Neutral\nrho|rho|rho|rho|1|" << quartic
            << "-c^2*(1/(s12-MS^2)+1/(s13-MS^2)+1/(s14-MS^2))\n"
            << "rho|rho|Y|Y|1|-(" << f << ")*c*<34>*[34]/(s12-MS^2)+(" << f << ")^2*("
            << "-<34>*[34]/2+([313>*[424>/2-MY^2*<34>*[34])/(s13-MY^2)"
            << "+([323>*[414>/2-MY^2*<34>*[34])/(s23-MY^2))\n======\n";
        out.close();
        return model(dir, 4, "Neutral");
    };
    for (const auto* stem : {"vars", "func", "prtcls"})
        fs::copy_file(dir / (std::string(stem) + "1.mdl"), dir / (std::string(stem) + "4.mdl"));
    const auto truth = reference("2*g", "d");
    const auto rescaled = reference("-3*g", "5*d");
    compare(sew(a, two), truth.retrieve_amplitude(two), two);
    compare(sew(b, two), rescaled.retrieve_amplitude(two), two);
    compare(sew(shifted, two), truth.retrieve_amplitude(two), two);
    compare(sew(a, four), truth.retrieve_amplitude(four), four);
    compare(sew(shifted, four), rescaled.retrieve_amplitude(four), four);
    compare(sew(a, two), sew(b, two), two, false);
    compare(sew(a, four), sew(shifted, four), four, false);

    // The full scalar row includes its three exchange channels. The other
    // four-point row is deliberately wrong and must never enter the sewing.
    {
        std::ofstream out(dir / "amps4.mdl");
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "Neutral\nSewingModel 1\nSewing4 rho rho rho rho\n"
               "Y|Y|rho||2*g|<12>*[12]\nrho|rho|rho||c|1\n"
               "rho|rho|rho|rho|1|d-c^2*(1/(s12-MS^2)+1/(s13-MS^2)+1/(s14-MS^2))\n"
               "rho|rho|Y|Y|97|<34>*[34]\n======\n";
    }
    const model decoy(dir, 4, "Neutral");
    const auto paired = make_sewing_model(elementary, decoy);
    require(paired.inputs == a.inputs, "Used an unselected four-point row");
    compare(sew(paired, two), decoy.retrieve_amplitude(two), two, false);
    compare(sew(paired, two), sew(a, two), two);
    compare(sew(paired, four), sew(a, four), four);

    const auto reject = [](const model& source, const std::string& why) {
        try { (void)make_sewing_model(source); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error(why);
    };
    reject(toy(dir, 5, "2*g", "d", "<12>^2+[12]^2"),
           "A higher-derivative scalar-vector interaction used the minimal spin sum");
    reject(toy(dir, 6, "2*g", "d", "<12>*[12]", "rho|Y|Y||3*g|<23>*[23]\n"),
           "Two rows for the same cubic were accepted");
    reject(toy(dir, 7, "2*g", "d", "<12>*[12]", "rho|rho|Y|Y|3*g^2|<34>*[34]\n"),
           "Ignored an independent scalar-vector coupling");
    reject(toy(dir, 8, "2*g", "d", "<12>*[12]", "Y|Y|Y|Y|1|<12>*[12]*<34>*[34]\n"),
           "Ignored an independent vector interaction");
    const auto redundant = toy(dir, 9, "2*g", "d", "<12>*[12]", "rho|rho|Y|Y|2*g^2|<34>*[34]\n");
    compare(sew(make_sewing_model(redundant), two), sew(a, two), two);
}

void check_qed(const fs::path& root) {
    const auto pure = make_sewing_model(model(root / "models", 3, "QED"));
    require(pure.inputs.empty() && !pure.blocks.corrections,
            "A cubic-only model acquired a local product");
    const model catalog(root / "models", 4, "QED", 6);
    for (const auto& p : {legs{"e","E","E","e","A.+"},
                          legs{"e","E","A.+","A.-","A.-","A.-"}})
        compare(sew(pure, p), catalog.retrieve_amplitude(p), p);
}

// Rotate one helicity's cubic to test the orientation of the open spinor slots.
void check_slots(const fs::path& root, const fs::path& dir) {
    fs::create_directories(dir);
    for (const auto* stem : {"vars", "func", "prtcls", "extlib"}) {
        const auto path = root / "models" / (std::string(stem) + "1.mdl");
        if (fs::exists(path)) fs::copy_file(path, dir / path.filename());
    }
    std::ifstream in(root / "models/amps1.mdl");
    std::ofstream out(dir / "amps1.mdl");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    unsigned moved = 0;
    for (std::string line; std::getline(in, line);) {
        std::string row = line;
        row.erase(std::remove(row.begin(),row.end(),' '),row.end());
        if (row.find("W+|W-|A.+||")==0) {
            const auto rest = row.substr(row.find("||")+2);
            line = "A.+|W+|W-||" + rest.substr(0,rest.find('|')) + "|x23*<23>^2";
            ++moved;
        }
        out << line << '\n';
    }
    out.close();
    const model reduced(dir, 1, "SM");
    require(moved==1 && reduced.vertices().size()==72, "Unexpected SM fixture");
    const auto rotated = make_sewing_model(reduced);
    const auto ordinary = make_sewing_model(model(root/"models",1,"SM"));
    for (const auto& p : {legs{"Z","Z","h","h","h"}, legs{"W+","W-","h","h"},
                          legs{"W+","W-","A.+","Z"}, legs{"W+","W-","A.+","A.-"}})
        compare(sew(rotated,p),sew(ordinary,p),p);
}

// Recreate the crossed-contraction input of the older calculation in a
// temporary model. The two rows should only save a completion step. Use
// the signed amplitude to check the polynomial part as well as the poles.
void check_ordinary(const fs::path& root, const fs::path& dir) {
    fs::create_directories(dir);
    for (const auto* stem : {"vars", "func", "prtcls", "extlib"}) {
        const auto path = root / "models" / (std::string(stem) + "1.mdl");
        if (fs::exists(path)) fs::copy_file(path, dir / path.filename());
    }
    std::ifstream in(root / "models/amps1.mdl");
    std::ofstream out(dir / "amps1.mdl");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    for (std::string line; std::getline(in,line) && line.find("====")!=0;)
        out << line << '\n';
    out << "W+|W-|h|h|EE^2/(2*MW^2*SW^2)|<12>*[12]\n"
           "Z|Z|h|h|EE^2/(2*MW^2*SW^2)|<12>*[12]\n======\n";
    out.close();
    const model minimal(root/"models",1,"SM"), legacy(dir,1,"SM");
    require(legacy.vertices().size()==minimal.vertices().size()+2, "Missing crossed terms");
    construct_options settings;
    settings.method = reconstruction_method::diagrams;
    settings.validation.seed = 48000001;
    settings.workers = 1;
    for (const auto& p : {legs{"h","h","Z","Z"}, legs{"h","h","W+","W-"}}) {
        settings.reference_amplitude = sew(make_sewing_model(minimal),p);
        for (const auto& source : {minimal,legacy}) {
            amplitude old(p,source);
            old.construct(settings);
            require(old.last_construction().validation.passed() &&
                    old.last_construction().final_method==reconstruction_method::ordinary,
                    "Ordinary completion disagrees with direct sewing for " + label(p));
        }
    }
}

void check_sm(const fs::path& root) {
    const model elementary(root / "models", 1, "SM");
    const auto direct = make_sewing_model(elementary);
    const model catalog(root / "models", 2, "SM", 5);
    const auto paired = make_sewing_model(elementary, catalog);
    for (const auto* input : {&direct, &paired}) {
        require(input->inputs == std::vector<legs>{{"h","h","h","h"}}, "Expected one SM input");
        require(input->blocks.corrections == 9, "Missing SM local product");
    }
    const model ref(root / "tests/reference-models/calchep", 1, "Feynman");
    validation_options opt;
    opt.points = 12;
    opt.workers = 1;
    opt.seed = 20261219;
    const auto check = [&](const legs& p, bool stored = false) {
        const auto candidate = sew(direct, p);
        if (stored) {
            compare(candidate, catalog.retrieve_amplitude(p), p);
            compare(candidate, sew(paired, p), p);
        }
        amplitude audit(p, elementary);
        audit.set_feynman_model(ref);
        const auto row = audit.screen_feynman(candidate, opt);
        require(row.status == check_outcome::pass && row.compared == opt.points &&
                row.nonzero && !row.failures, "Signed Feynman check for " + label(p) +
                " at seed " + std::to_string(row.first_failure_seed.value_or(*opt.seed)) + " " + row.detail);
        std::cout << label(p) << " passed " << row.compared << " signed comparisons\n";
    };
    // A chain with three scalars catches the erroneous use of the middle
    // cubic in two simultaneous contractions. Four allow two disjoint ones.
    for (const legs& pair : {legs{"W+", "W-"}, legs{"Z", "Z"}}) {
        legs p = pair;
        for (int k = 1; k <= 4; ++k) {
            p.push_back("h");
            if (k >= 2) check(p, k <= 3);
        }
    }
    check({"W+","W-","A.+","A.+"});
    check({"W+","W-","A.+","A.-"});
    check({"W+","W-","Z","A.-"});
    check({"W+","W-","W+","W-"});
    check({"W+","W-","Z","Z"});
    check({"W+","W-","h","h","Z"});
    check({"W+","W-","h","h","A.+","A.-"});
    check({"u","U","G.+","G.-","W+","W-","A.+"});
    check({"G.+","G.-","G.+","G.-","G.+","G.-"});
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("Supply the repository root and a temporary parent");
    scratch tmp(argv[2]);
    check_toy(tmp.dir);
    check_slots(argv[1],tmp.dir/"rotated");
    check_ordinary(argv[1],tmp.dir/"legacy");
    check_qed(argv[1]);
    check_sm(argv[1]);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
