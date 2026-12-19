// Exercise the public file writer, constructor selection and partial cut audit.
#include "hepcat.hpp"
#include "validation_inventory.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>
#include <stdexcept>

using namespace hepcat;
namespace fs = std::filesystem;
using legs = std::vector<std::string>;
namespace {
void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

template<class F> void rejects(F f, const char* why) {
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error(why);
}

struct scratch {
    fs::path dir;
    explicit scratch(fs::path parent) {
        fs::create_directories(parent);
        dir = parent / std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
        require(fs::create_directory(dir), "new test directory");
    }
    ~scratch() { std::error_code ignored; fs::remove_all(dir, ignored); }
};

std::string contents(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    require(in.good(), "could not open " + path.string());
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// Exercise discovery on unmarked, low-point tables. Keep the much larger
// higher-point amplitudes out of the temporary fixture.
void unmarked_copy(const fs::path& src, const fs::path& dir, int number) {
    const auto suffix = std::to_string(number) + ".mdl";
    for (const auto* stem : {"vars", "func", "prtcls", "extlib"}) {
        const auto file = src / (stem + suffix);
        if (fs::exists(file)) fs::copy_file(file, dir / file.filename());
    }
    const auto table = "amps" + suffix;
    std::ifstream input(src / table);
    std::ofstream output(dir / table);
    output.exceptions(std::ios::failbit | std::ios::badbit);
    require(input.good(), "missing fixture " + table);
    for (std::string line; std::getline(input, line);) {
        if (line.rfind("====", 0)==0 || (line.rfind("P1", 0)==0 && line.find("P5")!=line.npos)) break;
        if (line.rfind("SewingModel ", 0) == 0 || line.rfind("Sewing4 ", 0) == 0 ||
            line.rfind("AmplitudeParts ", 0) == 0) continue;
        output << line << '\n';
    }
    output << "======\n";
}

void check_update(const fs::path& dir, unsigned elementary, unsigned catalog, std::size_t expected) {
    const auto path = dir / ("amps" + std::to_string(catalog) + ".mdl");
    const auto original = contents(path);
    require(!model(dir, catalog).has_sewing_flags(), "fixture already marked");
    require(update_sewing_flags(dir, elementary, catalog) == expected, "wrong number of discovered inputs");
    const auto marked = contents(path);
    const model loaded(dir, catalog);
    require(loaded.has_sewing_flags(), "missing model declaration");
    require(std::count_if(loaded.vertices().begin(), loaded.vertices().end(),
            [](const auto& v) { return v.sewing_input; }) == static_cast<std::ptrdiff_t>(expected),
            "wrong number of flagged rows");
    require(marked.substr(marked.find("P1")) == original.substr(original.find("P1")),
            "updating flags rewrote amplitude rows");
    require(update_sewing_flags(dir, elementary, catalog) == expected && contents(path) == marked,
            "flag generation is not idempotent");
    auto bad = marked;
    const auto header = bad.find("SewingModel ");
    require(header != bad.npos, "missing sewing header");
    bad.replace(header, bad.find('\n', header) - header, "SewingModel " + std::to_string(expected+1));
    std::ofstream(path, std::ios::trunc) << bad;
    rejects([&] { model broken(dir, catalog); }, "accepted a missing sewing flag");
    bad.insert(bad.find('\n', header) + 1, "Sewing4 invalid invalid invalid invalid\n");
    std::ofstream(path, std::ios::trunc) << bad;
    rejects([&] { model broken(dir, catalog); }, "accepted a dangling sewing flag");
    require(update_sewing_flags(dir, elementary, catalog)==expected && contents(path)==marked,
            "could not regenerate stale sewing flags");
}

std::size_t passed_poles(const validation_report& checks) {
    return std::count_if(checks.checks.begin(), checks.checks.end(), [](const auto& row) {
        return row.kind == "Physical" && row.samples && row.status == check_outcome::pass;
    });
}

void check_direct(amplitude& amp, construct_options settings, bool complete) {
    bool notified = false;
    settings.progress = [&](const std::string& stage) {
        if (stage.find("Skipped ") == 0) notified = true;
    };
    amp.construct(settings);
    const auto& report = amp.last_construction();
    require(report.first_method == reconstruction_method::sewing &&
            report.final_method == reconstruction_method::sewing &&
            (amp.last_factorization().route == "FourPointMatchedSewing" ||
             amp.last_factorization().route == "ElementarySewing") &&
            amp.diagrams().empty(), "expected direct sewing");
    const auto& check = report.validation;
    std::cout << "Checked " << passed_poles(check) << " residues, skipped "
              << check.skipped_residues.size() << std::endl;
    require(check.passed_available() && check.passed() == complete &&
            check.skipped_residues.empty() == complete && notified == !complete,
            "unexpected validation coverage or missing notice");
}
}

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("supply the model directory and temporary parent");
    const fs::path src = argv[1];
    scratch tmp(argv[2]);
    const auto sm = tmp.dir / "sm", qed = tmp.dir / "qed";
    const auto tables = tmp.dir / "catalogs";
    fs::create_directory(tables);
    for (int n = 1; n <= 5; ++n) unmarked_copy(src, tables, n);
    const model original(tables, 2, "SM");
    check_update(tables, 1, 2, 1);
    check_update(tables, 3, 4, 0);
    check_update(tables, 3, 5, 0);
    std::cout << "Build matched SM inputs" << std::endl;
    write_sewing_model(src, 1, 2, sm);
    rejects([&] { write_sewing_model(src, 1, 2, sm); }, "overwrote existing directory");
    const model cubic(sm, 1, "SM"), four(sm, 2, "SM"), full(src, 2, "SM", 5);
    require(cubic.is_sewing_cubic() && four.is_sewing_four_point() && cubic.vertices().size()==71,
            "missing SM markers or cubics");
    std::set<legs> expected = {{"h","h","h","h"}};
    const model regenerated(tables, 2, "SM");
    const auto assert_flags = [&](const model& catalog) {
        require(catalog.has_sewing_flags(), "SM catalog lacks sewing flags");
        std::set<legs> flags;
        for (const auto& v : catalog.vertices())
            if (v.sewing_input) flags.insert(v.legs);
        require(flags.size()==1, "expected the scalar input only");
        for (const auto& v : four.vertices())
            require(flags.count(v.legs)==1, "SM sewing flag differs from the generated pair");
    };
    require(!full.has_sewing_flags(), "The full SM table should not require flags");
    assert_flags(regenerated);
    require(regenerated.sewing_inputs().vertices().size()==72, "unexpected SM construction inputs");
    const model only_three(tables, 2, "SM", 3);
    rejects([&] { only_three.sewing_inputs(); }, "silently dropped required SM four-point inputs");
    for (const auto& v : four.vertices()) {
        auto row = std::find_if(expected.begin(), expected.end(), [&](const legs& names) {
            return std::is_permutation(names.begin(), names.end(), v.legs.begin(), v.legs.end());
        });
        require(row != expected.end(), "unexpected four-point input");
        expected.erase(row);
        require(std::any_of(full.vertices().begin(), full.vertices().end(), [&](const auto& original) {
            return original.legs == v.legs;
        }), "reordered four-point input");
    }
    require(expected.empty(), "missing SM input");
    const auto inputs = make_sewing_model(cubic, four);
    require(inputs.blocks.corrections==9, "expected nine collected products from one input");
    construct_options settings;
    settings.validation.seed = 721833;
    settings.workers = 1;
    const legs h4(4,"h"), h5(5,"h"), h6(6,"h");
    amplitude calibrated(h5, cubic, four);
    settings.reference_amplitude = full.retrieve_amplitude(h5);
    check_direct(calibrated, settings, true);
    require(passed_poles(calibrated.last_construction().validation)==10, "missing cubic/four cuts");
    std::cout << "Partial six-point inventory" << std::endl;
    settings.reference_amplitude.reset();
    amplitude partial(h6, inputs);
    check_direct(partial, settings, false);
    const auto& checks = partial.last_construction().validation;
    require(passed_poles(checks)==10 && checks.skipped_residues.size()==15,
            "expected ten four-by-four audits and fifteen missing five-point inputs");
    // Check an archived result before constructing anything on this object.
    // A partial screen cannot report a full validation or interpret absent
    // five-point inputs as zero.
    amplitude frozen(h6, inputs);
    auto screen = validation_detail::residue_screen::run(frozen, partial.final_amplitude(), settings.validation);
    require(passed_poles(screen)==10 && screen.skipped_residues==checks.skipped_residues &&
            !screen.passed_available() && screen.numerical.empty() && !screen.requested &&
            std::none_of(screen.checks.begin(), screen.checks.end(), [](const auto& row) {
                return row.kind=="HighEnergy" || row.status!=check_outcome::pass;
            }), "residue-only check changed coverage or claimed more work");
    screen = validation_detail::residue_screen::run(frozen, amp_expression("0", frozen.external_masses()),
                                                    settings.validation);
    require(screen.skipped_residues.size()==15 && std::any_of(screen.checks.begin(), screen.checks.end(),
            [](const auto& row) { return row.kind=="Physical" && row.status==check_outcome::fail; }),
            "frozen screen ignored a mismatch on a known channel");
    const auto wrong = partial.validate(amp_expression("0", partial.external_masses()), settings.validation);
    require(!wrong.passed_available() && wrong.skipped_residues.size()==15 &&
            std::any_of(wrong.checks.begin(), wrong.checks.end(), [](const auto& row) {
                return row.kind == "Physical" && row.status == check_outcome::fail;
            }), "missing inputs concealed a wrong residue on an available channel");
    amplitude audited(h6, inputs, full);
    check_direct(audited, settings, true);
    require(passed_poles(audited.last_construction().validation)==25, "incomplete six-point inventory");
    require(audited.final_amplitude().str()==partial.final_amplitude().str(), "catalog changed construction");
    std::cout << "Method selection" << std::endl;
    const model elementary(src, 1, "SM");
    require(!elementary.has_sewing_flags(), "elementary model was marked");
    require(elementary.vertices().size()==72 &&
            std::count_if(elementary.vertices().begin(),elementary.vertices().end(),
                [&](const auto& row){return row.legs==h4;})==1, "unexpected elementary interactions");
    amplitude minimal(h6,elementary);
    settings.reference_amplitude = audited.final_amplitude();
    check_direct(minimal,settings,false);
    settings.reference_amplitude.reset();
    require(minimal.last_factorization().route=="ElementarySewing" &&
            minimal.last_construction().validation.skipped_residues.size()==25,
            "mistook a local four-Higgs interaction for a full lower amplitude");
    amplitude duplicated(h5,elementary,elementary);
    check_direct(duplicated,settings,false);
    for (const legs pair : {legs{"Z","Z"},legs{"W+","W-"}}) {
        const legs p{"h","h",pair[0],pair[1]};
        amplitude direct(p,elementary);
        settings.reference_amplitude = full.retrieve_amplitude(p);
        check_direct(direct,settings,true);
        require(passed_poles(direct.last_construction().validation)==3,"missing cubic residue");
        settings.method = reconstruction_method::diagrams;
        direct.construct(settings);
        require(direct.last_construction().final_method==reconstruction_method::ordinary &&
                direct.last_construction().validation.passed(),"ordinary reconstruction from cubics");
        settings.method = reconstruction_method::automatic;
        check_direct(direct,settings,true);
        settings.reference_amplitude.reset();
    }
    amplitude normal(h4, elementary, original);
    check_direct(normal,settings,true);
    amplitude old_catalog(h5,regenerated);
    check_direct(old_catalog,settings,true);
    amplitude from_catalog(h6,elementary,full);
    settings.reference_amplitude = audited.final_amplitude();
    check_direct(from_catalog, settings, true);
    settings.reference_amplitude.reset();
    require(passed_poles(from_catalog.last_construction().validation)==25,
            "full catalog lost residue coverage");
    amplitude with_lower(h4, elementary, full);
    check_direct(with_lower, settings, true);
    settings.method = reconstruction_method::diagrams;
    with_lower.construct(settings);
    require(with_lower.last_construction().final_method==reconstruction_method::ordinary &&
            !with_lower.diagrams().empty(), "could not override sewing");
    settings.method = reconstruction_method::automatic;
    amplitude toggle(h4, cubic, four);
    check_direct(toggle, settings, true);
    settings.method = reconstruction_method::diagrams;
    toggle.construct(settings);
    require(toggle.last_construction().final_method==reconstruction_method::ordinary &&
            !toggle.diagrams().empty(), "diagram override ignored");
    settings.method = reconstruction_method::automatic;
    check_direct(toggle, settings, true);
    const legs charged{"U","d","Z","W+","h"};
    amplitude crossed(charged, inputs, full);
    settings.reference_amplitude = full.retrieve_amplitude(charged);
    check_direct(crossed, settings, true);
    settings.reference_amplitude.reset();
    const legs leptons{"ne","Ne","nm","Nm","nl","Nl"};
    amplitude no_targets(leptons, inputs);
    check_direct(no_targets, settings, false);
    require(passed_poles(no_targets.last_construction().validation)==0, "absent cut counted as passed");
    amplitude targets(leptons, inputs, full);
    check_direct(targets, settings, true);
    require(passed_poles(targets.last_construction().validation)>0, "complete lepton cuts skipped");
    settings.reference_amplitude = amp_expression("0", calibrated.external_masses());
    rejects([&] { calibrated.construct(settings); }, "accepted an incorrect independent reference");
    require(calibrated.last_construction().validation.passed(), "failed retry destroyed a verified result");

    std::cout << "Check a cubic-only theory" << std::endl;
    write_sewing_model(src, 3, 4, qed);
    const model charge(qed,1,"QED"), local(qed,2,"QED"), catalog(src,4,"QED",4);
    require(local.vertices().empty() && local.is_sewing_four_point(), "QED received extra contacts");
    const legs electrons{"e","E","E","e"};
    amplitude four_fermions(electrons, charge, local);
    settings.reference_amplitude = catalog.retrieve_amplitude(electrons);
    check_direct(four_fermions, settings, true);
    const model vertices(src,3,"QED"), spurious(src,5,"QED",4);
    require(!vertices.has_sewing_flags(), "QED elementary model was marked");
    require(!catalog.has_sewing_flags() && !spurious.has_sewing_flags(), "unexpected QED flags");
    amplitude qed_catalog(electrons, vertices);
    check_direct(qed_catalog, settings, true);
    const legs mixed{"e","E","A.+","A.-"};
    settings.reference_amplitude = catalog.retrieve_amplitude(mixed);
    amplitude emission(mixed, vertices, catalog);
    check_direct(emission, settings, true);
    require(emission.final_amplitude().complexity() <= 10, "lost the mixed endpoint contraction");
    const model old_qed(tables,4,"QED"), old_cyclic(tables,5,"QED");
    rejects([&] { amplitude conflict(mixed, old_qed, old_cyclic); }, "accepted different sewing catalogs");
    const model through_five(src, 4, "QED", 5);
    for (const auto& [labels, bound] : std::vector<std::pair<legs, std::size_t>>{
            {{"e","E","A.+","A.+"}, 1}, {{"e","E","A.-","A.-","A.-"}, 27},
            {{"e","E","A.-","A.+","A.-"}, 71}}) {
        settings.reference_amplitude = through_five.retrieve_amplitude(labels);
        amplitude line(labels, vertices, through_five);
        check_direct(line, settings, true);
        require(line.final_amplitude().complexity() <= bound, "lost the short charged-line contraction");
        const auto& checks = line.last_construction().validation.numerical;
        require(std::any_of(checks.begin(), checks.end(), [](const auto& probe) {
            return probe.kind == "FinalReduction" && probe.status == check_outcome::pass &&
                   probe.compared == 10000 && !probe.failures;
        }), "no signed comparison with the explicit sewing");
    }
    settings.reference_amplitude = catalog.retrieve_amplitude(mixed);
    settings.pole_preference = generation_references::cyclic;
    amplitude cyclic(mixed, vertices, spurious);
    cyclic.construct(settings);
    emission.construct(settings);
    require(emission.last_factorization().route != "ElementarySewing" &&
            emission.last_construction().validation.passed() &&
            cyclic.last_factorization().route != "ElementarySewing" &&
            cyclic.last_factorization().route != "FourPointMatchedSewing" &&
            cyclic.last_construction().validation.passed(), "physical sewing overrode cyclic references");
    rejects([&]{ amplitude bad(h5,cubic,full); }, "accepted a mismatched input pair");
    std::ofstream(sm/"amps2.mdl",std::ios::trunc) << "incomplete\n";
    rejects([&]{ amplitude bad(h5,cubic,model(sm,2,"SM")); }, "accepted a damaged sewing input");
    std::cout << "Sewing model checks passed\n";
    return 0;
} catch (const construction_validation_error& e) {
    std::cerr << e.what() << '\n';
    for (const auto& row : e.report.checks)
        if (row.status != check_outcome::pass) std::cerr << row.label << " " << row.detail << '\n';
    for (const auto& row : e.report.numerical)
        if (row.status != check_outcome::pass) std::cerr << row.kind << " " << row.detail << '\n';
    return 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
