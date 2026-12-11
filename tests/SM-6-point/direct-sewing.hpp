// Six-point study of sewing from restricted three- and four-point inputs.
// A frozen candidate is an explicit expression. Every subsequent test reads
// its exact graph, including when both stages run in the same process.
#pragma once
#include "expression-archive.hpp"
#include "runner-output.hpp"
#include "sewing_blocks.hpp"
#include "process_memory.hpp"
#include "residue.hpp"
#include <chrono>
#include <set>
#include <string_view>

namespace sm_six {
namespace fs = std::filesystem;
using namespace hepcat;

inline constexpr unsigned screen_points = 256;

struct direct_options {
    fs::path seeds, source;
    std::vector<std::string> legs;
    bool freeze_only = false, screen = false;
};

inline direct_options direct_arguments(int count, char** args) {
    if (count < 8 || std::string_view(args[0]) != "--seeds")
        throw std::invalid_argument("Direct sewing requires --seeds DIRECTORY and six external legs");
    direct_options opts;
    opts.seeds = fs::canonical(args[1]);
    int i = 2;
    const std::string_view action(args[i]);
    if (action == "--freeze-only") {
        opts.freeze_only = true;
        ++i;
    } else if (action == "--audit-frozen" || action == "--screen-frozen") {
        if (++i >= count) throw std::invalid_argument("Missing frozen candidate directory");
        opts.source = fs::canonical(args[i++]);
        opts.screen = action == "--screen-frozen";
    }
    if (count - i != 6) throw std::invalid_argument("Direct sewing requires six all-incoming legs");
    opts.legs.assign(args+i, args+count);
    return opts;
}

inline void direct_status(const fs::path& dir, std::string_view status,
                          const std::string& detail) {
    write_text(dir/"direct-result.tmp", detail + "\n");
    fs::rename(dir/"direct-result.tmp", dir/"direct-result.txt");
    write_text(dir/"status.tmp", std::string(status)+"\n");
    fs::rename(dir/"status.tmp", dir/"status");
}

inline std::vector<std::string> ordered_masses(const model& sm, const std::vector<std::string>& legs) {
    std::vector<std::string> masses;
    for (const auto& leg : legs) masses.push_back(sm.particle(leg).mass);
    return masses;
}

inline void verify_multiplicity(const model& input, std::size_t multiplicity, std::size_t count) {
    if (input.vertices().size() != count || std::any_of(input.vertices().begin(),input.vertices().end(),
            [&](const auto& v) { return v.legs.size()!=multiplicity || v.pending_constructive_derivation; }))
        throw std::invalid_argument("Expected exactly "+std::to_string(count)+" complete "+
                                    std::to_string(multiplicity)+"-point rows in the restricted SM model");
}

inline void freeze_direct(const fs::path& output, const direct_options& run, const model& cubics) {
    using clock = std::chrono::steady_clock;
    const auto start = clock::now();
    // The input writer selects the required rows into a separate directory.
    // Read the complete files so an accidental extra row fails the audit.
    const model four(run.seeds,2,"SM");
    verify_multiplicity(four,4,9);
    auto blocks = generation::match_vector_blocks(cubics,four);
    if (!blocks || blocks->corrections != 9)
        throw reconstruction_unresolved("Could not match all nine SM four-point sewing inputs");
    const auto assembled = clock::now();
    std::size_t trees = 0;
    const auto candidate = generation::sew_matched_trees(*blocks,run.legs,trees);
    const auto finish = clock::now();
    // Store the dependency graph once, including zeros. Expanding a shared
    // spinor subexpression at every occurrence can exhaust memory on six legs.
    Algebra arena;
    const auto root = validation_detail::import_expression(arena,candidate);
    std::ofstream out(output/"amplitude.expr.tmp");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    sm_catalog::write_expression(out,arena,{run.legs,ordered_masses(cubics,run.legs),root});
    out.close();
    fs::rename(output/"amplitude.expr.tmp",output/"amplitude.expr");
    std::ostringstream stats;
    stats << std::setprecision(12) << "Method direct\nSewing route FourPointMatchedSewing"
          << "\nSewn elementary trees " << trees
          << "\nMatched four-point inputs " << blocks->corrections
          << "\nCalibration seconds " << std::chrono::duration<double>(assembled-start).count()
          << "\nSewing seconds " << std::chrono::duration<double>(finish-assembled).count()
          << "\nExpression leaves " << candidate.leaf_count()
          << "\nSaved graph bytes " << fs::file_size(output/"amplitude.expr") << '\n';
    write_text(output/"construction.txt",stats.str());
    fs::copy_file(run.seeds/"sewing-inputs.json",output/"sewing-inputs.json");
    std::ostringstream boundary;
    boundary << std::setprecision(12) << "Construction seconds " << std::chrono::duration<double>(clock::now()-start).count()
             << "\nConstruction peak RSS (bytes) " << highWaterRSS() << '\n';
    write_text(output/"before-validation.txt",boundary.str());
    write_text(output/"frozen.txt","FourPointMatchedSewing\n");
    std::cout << stats.str() << std::flush;
}

inline std::string file_text(const fs::path& path) {
    std::ifstream stream(path);
    if (!stream) throw std::runtime_error("Cannot read "+path.string());
    return {std::istreambuf_iterator<char>(stream),{}};
}

inline amp_expression read_direct(const fs::path& source, const std::vector<std::string>& legs,
                                  const std::vector<std::string>& expected_masses) {
    std::ifstream stream(source/"amplitude.expr");
    Algebra arena;
    const auto saved = sm_catalog::read_expression(stream,arena);
    if (saved.particles != legs || saved.masses != expected_masses)
        throw std::runtime_error("Frozen expression has different external legs or masses");
    return amp_expression(arena,saved.root,saved.masses);
}

inline void reuse_direct(const fs::path& source, const fs::path& output, const fs::path& seeds,
                         bool screen) {
    if (file_text(source/"frozen.txt") != "FourPointMatchedSewing\n" ||
        file_text(source/"sewing-inputs.json") != file_text(seeds/"sewing-inputs.json"))
        throw std::runtime_error("Frozen input receipt does not match the restricted sewing model");
    for (const auto* name : {"before-validation.txt","construction.txt","sewing-inputs.json"})
        fs::copy_file(source/name,output/name);
    if (screen) return;
    // Both directories can share immutable bytes. A cross-device copy is
    // published atomically when node scratch and results use different disks.
    std::error_code error;
    fs::create_hard_link(source/"amplitude.expr",output/"amplitude.expr",error);
    if (error) {
        fs::copy_file(source/"amplitude.expr",output/"amplitude.expr.tmp");
        fs::rename(output/"amplitude.expr.tmp",output/"amplitude.expr");
    }
    fs::copy_file(source/"frozen.txt",output/"frozen.txt");
}

inline int audit_direct(const fs::path& root, const fs::path& output, const direct_options& run,
                        const model& cubics, validation_options options) {
    const auto source = run.screen ? run.source : output;
    const auto candidate = read_direct(source,run.legs,ordered_masses(cubics,run.legs));
    const model reference(root/"tests/reference-models/calchep",1,"Feynman");
    if (run.screen) {
        // Screening uses the same Feynman comparison and precision replay
        // as validation. It needs no factorization model.
        amplitude audit(run.legs,cubics);
        audit.set_feynman_model(reference);
        options.points = screen_points;
        const auto signed_row = audit.screen_feynman(candidate,options);
        validation_report screen;
        screen.seed = *options.seed;
        screen.requested = options.points;
        screen.numerical.push_back(signed_row);
        save_checks(output,screen);
        const bool passed = signed_row.status == check_outcome::pass &&
                            signed_row.compared == options.points && !signed_row.failures;
        const std::string status = passed ? "SCREEN_AGREES" :
            (signed_row.status == check_outcome::fail ? "SCREEN_MISMATCH" : "SCREEN_UNRESOLVED");
        direct_status(output,status,status+"\nSigned samples "+std::to_string(signed_row.compared));
        std::cout << status << std::endl;
        return passed ? 0 : 1;
    }

    // Only a frozen expression reaches this point. The complete lower
    // amplitudes now provide the physical residues for the independent audit.
    const model lower(root/"models",2,"SM",5);
    amplitude audit(run.legs,cubics,lower);
    audit.set_feynman_model(reference);
    const auto report = audit.validate(candidate,options);
    save_checks(output,report);
    bool signed_pass = false, signed_fail = false;
    for (const auto& row : report.numerical) {
        if (row.kind != "Feynman") continue;
        signed_fail = row.status == check_outcome::fail;
        signed_pass = row.status == check_outcome::pass && row.compared == options.points && row.failures==0;
    }
    bool residue_fail = false, other_fail = false;
    for (const auto& row : report.checks) {
        if (row.status != check_outcome::fail) continue;
        if (row.kind == "Physical") residue_fail = true;
        else other_fail = true;
    }
    const bool passed = report.passed() && signed_pass;
    const bool failed = residue_fail || other_fail || std::any_of(report.numerical.begin(),report.numerical.end(),
        [](const auto& r){return r.status == check_outcome::fail;});
    const std::string status = passed ? "NATIVE_PASS" : failed ? "VALIDATION_FAIL" : "VALIDATION_UNRESOLVED";
    std::ostringstream summary;
    summary << status << "\nCompletion applied no\nPhysical residue mismatch " << residue_fail
            << "\nOther intrinsic mismatch " << other_fail << "\nSigned Feynman mismatch " << signed_fail
            << "\nSigned Feynman passed " << signed_pass;
    direct_status(output,status,summary.str());
    std::cout << summary.str() << std::endl;
    return passed ? 0 : 1;
}

inline int run_direct(const fs::path& root, const fs::path& output, const construct_options& settings,
                      int argc, char** argv) {
    const auto run = direct_arguments(argc,argv);
    if (!fs::create_directories(output)) throw std::runtime_error("Output already exists: "+output.string());
    direct_status(output,"INCOMPLETE","Reading restricted construction inputs");
    std::string stage = "Read restricted models";
    try {
        std::ostringstream inputs;
        inputs << "All-incoming legs";
        for (const auto& leg : run.legs) inputs << ' ' << leg;
        inputs << "\nCheckout " << root << "\nRestricted sewing seeds " << run.seeds
               << "\nSeed " << *settings.validation.seed << "\nPoints " << (run.screen ? screen_points : settings.validation.points)
               << "\nWorkers " << settings.workers << "\nRequested method direct\n";
        if (!run.source.empty()) inputs << "Frozen source " << run.source << '\n';
        write_text(output/"inputs.txt",inputs.str());
        std::cout << inputs.str() << std::flush;
        const model cubics(run.seeds,1,"SM");
        verify_multiplicity(cubics,3,71);
        if (run.source.empty()) {
            stage = "Sew from restricted inputs";
            freeze_direct(output,run,cubics);
            if (run.freeze_only) {
                direct_status(output,"DIRECT_FROZEN","DIRECT_FROZEN\nCompletion applied no");
                return 0;
            }
        } else {
            stage = "Check frozen provenance";
            reuse_direct(run.source,output,run.seeds,run.screen);
        }
        stage = run.screen ? "Screen frozen expression" : "Validate frozen expression";
        auto validation = settings.validation;
        validation.workers = settings.workers;
        return audit_direct(root,output,run,cubics,validation);
    } catch (const reconstruction_unresolved& e) {
        const bool construction = stage == "Sew from restricted inputs";
        direct_status(output,construction ? "CONSTRUCTION_UNRESOLVED" : "VALIDATION_UNRESOLVED",stage+"\n"+e.what());
        throw;
    } catch (const std::exception& e) {
        direct_status(output,"ERROR",stage+"\n"+e.what());
        throw;
    }
}
} // namespace sm_six
