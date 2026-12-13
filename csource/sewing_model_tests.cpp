// Exercise the public file writer, constructor selection and partial cut audit.
#include "hepcat.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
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
            amp.last_factorization().route == "FourPointMatchedSewing" &&
            amp.diagrams().empty(), "marked input must go straight to sewing");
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
    std::cout << "Build matched SM inputs" << std::endl;
    write_sewing_model(src, 1, 2, sm);
    rejects([&] { write_sewing_model(src, 1, 2, sm); }, "overwrote existing directory");
    const model cubic(sm, 1, "SM"), four(sm, 2, "SM"), full(src, 2, "SM", 5);
    require(cubic.is_sewing_cubic() && four.is_sewing_four_point() && cubic.vertices().size()==71,
            "missing SM markers or cubics");
    std::set<legs> expected = {{"h","h","h","h"}, {"W+","W-","h","h"}, {"Z","Z","h","h"},
        {"W+","W-","W+","W-"}, {"W+","W-","Z","Z"}, {"W+","W-","Z","A.+"},
        {"W+","W-","Z","A.-"}, {"W+","W-","A.+","A.-"}, {"G.+","G.+","G.-","G.-"}};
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
    require(inputs.blocks.corrections==9, "expected nine fitted contacts");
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
    amplitude normal(h4, model(src,1,"SM"), full);
    normal.construct(settings);
    require(normal.last_construction().final_method==reconstruction_method::ordinary, "changed ordinary defaults");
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
