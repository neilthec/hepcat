// Native counterpart of SM-5-point-construction.nb. From the HEPCAT repository root:
//   cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
//   cmake --build tests/results/native-reduce-build --target hepcat-sm-five-point
//   tests/results/native-reduce-build/hepcat-sm-five-point --list
//   tests/results/native-reduce-build/hepcat-sm-five-point --family hhhhh
// Omit the filter for the full SM. --sector selects a notebook sector. Use --start-at
// FAMILY to continue a sweep at a family with an unfinished report. Each invocation
// writes a fresh run under tests/results/spinas-output/SM-5-point. The separate family result includes
// CalcHEP and MadGraph. --native-only runs the signed native checks alone.
// The default sews from model 1 alone. --sewing-model DIR selects an optional pair and checks
// residues with model 2 when available. --sewing-only DIR omits this catalog.
// RESIDUES_SKIPPED marks a saved expression with incomplete residue coverage.
// --method diagrams uses the ordinary models even if a sewing directory is given.
// --retrieve reads a complete five-point amplitude from SM model 2 and runs fresh checks.
// --audit-poles lists any stored four- or five-point expressions with a nonphysical denominator.
// The default is one worker and 100,000 phase-space points per numerical comparison.
// For a cancellation-sensitive colorless export, the driver also constructs the
// missing Bose-related helicity orderings and validates each explicit expression.

#include "hepcat.hpp"
#include "sewing_model.hpp"
#include "construction-progress.hpp"
#include "process_memory.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace hepcat;
using legs = std::vector<std::string>;

namespace {
template<class Text> struct inventory_entry {
    Text id, family_id, name, sector, particles, incoming, outgoing;
    bool has_tree;
    std::size_t labeled_helicities;
};
using entry = inventory_entry<std::string>;
constexpr inventory_entry<const char*> inventory_rows[] = {
// External labels, beam crossings and identifiers only.
#include "SM-5-point/process-labels.inc"
};
// A single loader keeps the compiler from expanding thousands of string constructors.
const std::vector<entry> inventory = [] {
    std::vector<entry> rows;
    rows.reserve(std::size(inventory_rows));
    for (const auto& r : inventory_rows)
        rows.push_back({r.id, r.family_id, r.name, r.sector, r.particles, r.incoming, r.outgoing,
                        r.has_tree, r.labeled_helicities});
    return rows;
}();

legs split(const std::string &line) {
    std::istringstream stream(line);
    legs out;
    for (std::string item; std::getline(stream, item, ',');) out.push_back(item);
    return out;
}
std::string species(const std::string &p) { return p.substr(0,p.find('.')); }
legs sorted(legs v) { std::sort(v.begin(),v.end()); return v; }

struct settings {
    fs::path root, output, spinas, sewing_dir;
    bool sewing_only = false;
    std::string family, sector, start, case_id;
    bool list = false, list_cases = false, native_only = false, retrieve = false, independent_helicities = false;
    bool audit_poles = false;
    std::size_t workers = 1;
    reconstruction_method method = reconstruction_method::automatic;
    external_options external;
};
std::size_t number(const std::string &text) {
    std::size_t value = 0;
    auto result = std::from_chars(text.data(), text.data()+text.size(), value);
    if (result.ec!=std::errc{} || result.ptr!=text.data()+text.size())
        throw std::invalid_argument("Expected an unsigned integer: "+text);
    return value;
}
settings options(int argc, char **argv) {
    settings s;
    s.external.points = 100000;
    bool method_given = false;
    auto set_method = [&](reconstruction_method value) {
        if (method_given && s.method != value) throw std::invalid_argument("Conflicting reconstruction methods");
        method_given = true;
        s.method = value;
    };
    for (int i=1; i<argc; ++i) {
        std::string arg=argv[i];
        if (arg=="--help") {
            std::cout << "hepcat-sm-five-point [--list | --list-cases | --audit-poles] [--sector NAME] [--family NAME|ID] [--case ID --native-only]\n"
                         "  [--start-at NAME|ID] [--native-only] [--method auto|ordinary|ordered|sewing|diagrams] [--independent-helicities] [--points N] [--seed N] [--workers N]\n"
                         "  [--sewing-model DIR | --sewing-only DIR]\n"
                         "  [--root DIR] [--output DIR] [--retrieve] [--spinas DIR] [--calchep DIR] [--madgraph DIR]\n"
                         "  [--python EXE] [--cmake EXE]\n"
                         "  --sewing-model reads a generated sewing pair and checks residues with model 2 if available.\n"
                         "  --sewing-only omits the lower-amplitude catalog. Skipped checks are reported.\n"
                         "  --method diagrams uses the ordinary SM models.\n";
            std::exit(0);
        }
        if (arg=="--list") { s.list=true; continue; }
        if (arg=="--audit-poles") { s.audit_poles=true; continue; }
        if (arg=="--list-cases") { s.list_cases=true; continue; }
        if (arg=="--ordered-residues") { set_method(reconstruction_method::ordered); continue; }
        if (arg=="--retrieve") { s.retrieve=true; continue; }
        if (arg=="--native-only") { s.native_only=true; continue; }
        if (arg=="--independent-helicities") { s.independent_helicities=true; continue; }
        if (++i==argc) throw std::invalid_argument("Missing value for "+arg);
        std::string value=argv[i];
        if (arg=="--method") set_method(notebook_output::method_option(value));
        else if (arg=="--sewing-model" || arg=="--sewing-only") {
            if (value.empty() || !s.sewing_dir.empty()) throw std::invalid_argument("Specify one sewing directory.");
            s.sewing_dir=value;
            s.sewing_only=arg=="--sewing-only";
        }
        else if (arg=="--root") s.root=value;
        else if (arg=="--output") s.output=value;
        else if (arg=="--case") s.case_id=value;
        else if (arg=="--sector") s.sector=value;
        else if (arg=="--family") s.family=value;
        else if (arg=="--start-at") s.start=value;
        else if (arg=="--workers") s.workers=number(value);
        else if (arg=="--points") s.external.points=number(value);
        else if (arg=="--seed") s.external.seed=number(value);
        else if (arg=="--calchep") s.external.calchep_directory=fs::absolute(value);
        else if (arg=="--madgraph") s.external.madgraph_directory=fs::absolute(value);
        else if (arg=="--spinas") s.spinas=fs::absolute(value);
        else if (arg=="--python") s.external.python_executable=value;
        else if (arg=="--cmake") s.external.cmake_executable=value;
        else throw std::invalid_argument("Unknown option "+arg);
    }
    if (s.retrieve && method_given) throw std::invalid_argument("Choose a construction method or --retrieve.");
    if (!s.sewing_dir.empty() && (s.retrieve || s.audit_poles))
        throw std::invalid_argument("Sewing inputs apply to construction only.");
    if (s.sewing_only && s.method!=reconstruction_method::automatic && s.method!=reconstruction_method::sewing)
        throw std::invalid_argument("The requested method needs the ordinary models. Omit --sewing-only.");
    if (s.retrieve && s.independent_helicities)
        throw std::invalid_argument("Independent helicity constructions require construction mode.");
    if (!s.case_id.empty() && !s.native_only && !s.list && !s.list_cases)
        throw std::invalid_argument("Use --native-only with --case. External comparisons require the full family.");
    if (s.root.empty()) {
        s.root=fs::current_path();
        while (!fs::is_regular_file(s.root/"models/amps1.mdl")) {
            const auto parent=s.root.parent_path();
            if (parent==s.root)
                throw std::invalid_argument("Specify the HEPCAT checkout with --root DIR");
            s.root=parent;
        }
    }
    s.root=fs::canonical(s.root);
    if (s.external.points<10000) throw std::invalid_argument("Use at least 10,000 points");
    if (!s.external.seed) s.external.seed=std::chrono::system_clock::now().time_since_epoch().count();
    if (s.output.empty()) s.output=s.root/"tests/results/spinas-output/SM-5-point";
    if (s.spinas.empty()) s.spinas=s.root.parent_path()/"spinas";
    auto &e=s.external;
    e.workers=s.workers;
    if (e.calchep_directory.empty()) e.calchep_directory=s.root.parent_path()/"CalcHEP/calchep_3.9.2";
    if (e.madgraph_directory.empty()) e.madgraph_directory=s.root.parent_path()/"MadGraph";
    if (e.python_executable=="python3") {
        std::ifstream launcher(e.madgraph_directory/"bin/mg5_aMC");
        std::string line;
        if (std::getline(launcher,line) && line.rfind("#!/",0)==0) {
            fs::path interpreter=line.substr(2);
            if (interpreter.filename().string().rfind("python",0)==0 && fs::is_regular_file(interpreter))
                e.python_executable=interpreter.string();
        }
    }
    e.runtime_directory=s.root/"source/internal/export";
    e.template_directory=s.root/"csource/external_templates";
    e.calchep_model_directory=s.root/"tests/reference-models/calchep";
    e.calchep_model_number=1;
    e.madgraph_model=(s.root/"tests/reference-models/madgraph/sm").string();
    e.madgraph_parameter_rules["lamWS"]=0;
    e.progress=notebook_output::print_stage;
    return s;
}

// Join a new three-point vertex to every possible leg of a smaller tree.
using multisets = std::set<legs>;
multisets attach(const multisets &bases, const std::map<std::string,multisets> &ends,
                 const model &sm) {
    multisets result;
    for (const auto &v:bases) for (std::size_t i=0;i<v.size();++i) {
        auto where=ends.find(sm.antiparticle(v[i]));
        if (where==ends.end()) continue;
        auto rest=v;
        rest.erase(rest.begin()+i);
        for (const auto &other:where->second) {
            legs joined=rest;
            joined.insert(joined.end(),other.begin(),other.end());
            result.insert(sorted(std::move(joined)));
        }
    }
    return result;
}

using family = std::vector<const entry*>;
std::vector<family> audit_inventory(const model &sm) {
    multisets cubic,quartic,complete,listed;
    std::map<std::string,multisets> ends;
    for (const auto &v:sm.vertices()) {
        if (v.legs.size()==4) { quartic.insert(sorted(v.legs)); continue; }
        if (v.legs.size()!=3) throw std::runtime_error("Unexpected elementary interaction order");
        cubic.insert(sorted(v.legs));
        for (std::size_t i=0;i<3;++i) {
            auto tail=v.legs;
            tail.erase(tail.begin()+i);
            ends[v.legs[i]].insert(sorted(tail));
        }
    }
    auto bases=attach(cubic,ends,sm);
    bases.insert(quartic.begin(),quartic.end());
    const auto trees=attach(bases,ends,sm);
    for (const auto &tree:trees) {
        multisets choices{{}};
        for (const auto &p:tree) {
            multisets next;
            for (auto partial:choices) {
                partial.push_back(p);
                next.insert(partial);
                if (p!=species(p)) { partial.back()=sm.antiparticle(p); next.insert(partial); }
            }
            choices=std::move(next);
        }
        for (auto v:choices) complete.insert(sorted(std::move(v)));
    }
    std::vector<family> groups;
    std::map<std::string,std::size_t> group_index;
    for (const auto &r:inventory) {
        auto p=split(r.particles), signature=sorted(p);
        if (p.size()!=5 || !listed.insert(signature).second || r.has_tree!=bool(trees.count(signature)))
            throw std::runtime_error("Notebook/tree inventory mismatch for "+r.id);
        legs in{species(p[0]),species(p[1])},out;
        for (std::size_t i=2;i<5;++i) out.push_back(species(sm.antiparticle(p[i])));
        if (in!=split(r.incoming) || out!=split(r.outgoing))
            throw std::runtime_error("Wrong physical crossing for "+r.id);
        auto [it,added]=group_index.emplace(r.family_id,groups.size());
        if (added) groups.emplace_back();
        groups[it->second].push_back(&r);
    }
    if (complete!=listed) throw std::runtime_error("Notebook omits or adds model particle/helicity multisets");
    return groups;
}

std::ofstream output(const fs::path &path) {
    std::ofstream out(path); out.exceptions(std::ios::badbit | std::ios::failbit);
    return out;
}
void save_checks(const fs::path &path,const validation_report &v) {
    auto out=output(path);
    out<<"seed "<<v.seed<<", points "<<v.requested<<"\n";
    for (const auto &r:v.checks)
        out<<r.kind<<'\t'<<r.label<<'\t'<<notebook_output::status(r.status)<<'\t'<<r.samples<<'\t'<<r.detail<<'\n';
    for (const auto &note:v.skipped_residues)
        out<<"Physical\t"<<note<<"\tSKIPPED\t0\tLower amplitudes unavailable\n";
    out << std::setprecision(std::numeric_limits<long double>::max_digits10);
    for (const auto &r:v.numerical) {
        out<<r.kind<<'\t'<<notebook_output::status(r.status)<<'\t'<<r.compared<<'\t'<<r.failures
           <<'\t'<<r.max_relative_error<<'\t'<<r.max_absolute_error<<"\treplays="<<r.replays<<"\tmax_replay_rel="<<r.max_replay_relative_error
           <<"\tmax_replay_abs="<<r.max_replay_absolute_error;
        if (r.first_raw_outlier_seed) out<<"\tfirst_raw_outlier_seed="<<*r.first_raw_outlier_seed;
        if (r.first_failure_seed) out<<"\tfirst_failure_seed="<<*r.first_failure_seed;
        out<<'\t'<<r.detail<<'\n';
    }
}

bool needs_independent_order(const validation_report& report) {
    const bool has_spurious = std::any_of(report.checks.begin(),report.checks.end(),
        [](const auto& row) {
            return row.kind=="Spurious" && row.status==check_outcome::pass && row.samples>0;
        });
    return has_spurious && std::any_of(report.numerical.begin(),report.numerical.end(),
        [](const auto& row) {
            return row.kind=="FinalReduction" && row.status==check_outcome::pass && row.replays>0;
        });
}

struct construction_target {
    std::string id;
    legs particles;
    bool independent_order = false;
};

// An independent ordering supplies another expression near a spurious pole.
// Exchanging identical legs in a Bose copy repeats the same arithmetic.
void add_helicity_orderings(const legs& labels, std::vector<construction_target>& targets,
                            std::set<legs>& scheduled, std::size_t& serial) {
    auto other=sorted(labels);
    do {
        if (std::equal(labels.begin(), labels.end(), other.begin(),
                [](const auto& a,const auto& b) { return species(a)==species(b); }) &&
            scheduled.insert(other).second)
            targets.push_back({"labeled-"+std::to_string(++serial),other,true});
    } while (std::next_permutation(other.begin(),other.end()));
}

enum class family_result { passed, skipped_residues, failed };

family_result run_family(const family &rows,const settings &s,const model &sm,
                const std::optional<sewing_model> &sewing,const std::optional<model> &cuts,
                const model &reference,const fs::path &run,std::ostream &ledger) {
    const auto &f=*rows.front();
    const auto dir=run/f.family_id;
    fs::create_directory(dir);
    std::vector<spinas_component> components;
    bool skipped=false;
    std::vector<construction_target> targets;
    std::set<legs> scheduled;
    for (const auto* row : rows) {
        auto labels=split(row->particles);
        scheduled.insert(labels);
        targets.push_back({row->id,std::move(labels)});
    }
    std::size_t serial=0;
    for (std::size_t index=0; index<targets.size(); ++index) {
        const auto target=targets[index];
        const auto& p=target.particles;
        const auto stem=dir/target.id;
        std::cout<<"  "<<target.id;
        for (const auto& particle : p) std::cout<<' '<<particle;
        std::cout<<std::endl;
        try {
            auto process=sewing ? amplitude(p,*sewing,cuts) : amplitude(p,sm,cuts.value());
            process.set_feynman_model(reference); // construct() consults this only in its final validation stage.
            construct_options opt;
            opt.method=s.method;
            opt.workers=s.workers;
            opt.validation.points=s.external.points;
            opt.validation.seed=s.external.seed;
            // Elapsed time includes other work on the user's computer. CPU time
            // gives a second measure when comparing the two constructors.
            std::clock_t validation_start = -1;
            opt.progress=[&](const std::string& stage) {
                if (stage=="Validate") validation_start=std::clock();
                notebook_output::print_stage(stage);
            };
            opt.validation.workers=s.workers;
            const auto cpu_start=std::clock();
            const auto start=std::chrono::steady_clock::now();
            auto amp=s.retrieve ? cuts->retrieve_amplitude(p) : process.construct(opt);
            if (s.retrieve) {
                const auto poles=cuts->nonphysical_denominators(p,amp);
                if (!poles.empty()) {
                    if (cuts->requires_physical_poles())
                        throw std::runtime_error("Stored amplitude has a displayed nonphysical denominator: "+poles.front());
                    std::cout << "    Stored representation has " << poles.size()
                              << " distinct nonphysical denominator factors." << std::endl;
                }
            }
            auto checks=s.retrieve ? process.validate(amp,opt.validation) : process.last_construction().validation;
            const auto cpu_end=std::clock();
            const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            const bool limited=!checks.skipped_residues.empty();
            if (!(limited ? checks.passed_available() : checks.passed()))
                throw construction_validation_error(std::move(checks));
            skipped|=limited;
            save_checks(stem.string()+".checks.tsv",checks);
            const auto &numerical=checks.numerical;
            if (std::none_of(numerical.begin(),numerical.end(),[&](const auto& r){
                return r.kind=="Feynman" && r.status==check_outcome::pass && r.compared==s.external.points;
            })) throw std::runtime_error("Missing signed Feynman comparison");
            notebook_output::write_expression(stem,amp);
            std::cout<<"    Complexity "<<amp.complexity()<<", "<<amp.leaf_count()<<" leaves, "
                     <<notebook_output::seconds(seconds)<<" total. Factorization: "
                     <<(s.retrieve ? "model retrieval" : process.last_factorization().route)<<std::endl;
            if (!s.retrieve) {
                const auto& report=process.last_construction();
                auto name=[](reconstruction_method m) {
                    switch (m) {
                        case reconstruction_method::automatic: return "auto";
                        case reconstruction_method::ordinary: return "ordinary";
                        case reconstruction_method::ordered: return "ordered";
                        case reconstruction_method::sewing: return "sewing";
                    }
                    throw std::logic_error("Unknown construction method");
                };
                std::cout << "      First method  " << name(report.first_method) << " (" << report.selection_reason << ")\n";
                if (!report.second_attempt_reason.empty())
                    std::cout << "      Tried both methods  " << report.second_attempt_reason << '\n';
                std::cout << "      Final method  " << name(report.final_method) << '\n';
                for (const auto &[stage, elapsed] : report.seconds)
                    std::cout << "      " << stage << "  " << notebook_output::seconds(elapsed) << '\n';
                if (cpu_start!=std::clock_t(-1) && validation_start!=std::clock_t(-1) &&
                    cpu_end!=std::clock_t(-1) && validation_start>=cpu_start && cpu_end>=validation_start)
                    std::cout << "      CPU seconds (construction, validation)  "
                              << double(validation_start-cpu_start)/CLOCKS_PER_SEC << ", "
                              << double(cpu_end-validation_start)/CLOCKS_PER_SEC << '\n';
                if (report.final_method==reconstruction_method::ordered)
                    std::cout << "      Retained updates  " << process.last_factorization().retained_updates
                              << "   Orders tried  " << process.last_factorization().channel_orders << '\n';
                const auto peak = highWaterRSS();
                if (peak > 0) std::cout << "      Process peak memory  " << peak / 1000000.0 << " MB\n";
            }
            if (const auto weight=amp.permutation_summand_complexity())
                std::cout<<"    Complexity of the displayed permutation summand: "<<*weight<<std::endl;
            if (target.independent_order) {
                auto ordering=output(stem.string()+".particles");
                for (const auto& leg : p) ordering<<leg<<'\n';
            }
            const auto status=limited ? "RESIDUES_SKIPPED" : target.independent_order ? "LABELED_PASS" :
                              s.retrieve ? "MODEL_PASS" : "NATIVE_PASS";
            ledger<<target.id<<'\t'<<f.name<<'\t'<<status<<'\t'<<amp.complexity()<<'\t'<<amp.leaf_count()
                  <<'\t'<<seconds<<"\t\t"<<std::endl;
            notebook_output::print_validation(checks);
            components.push_back({p,amp});
            if (!target.independent_order) {
                const bool check_conditioning=!s.retrieve && !s.native_only && needs_independent_order(checks)
                    && std::all_of(p.begin(),p.end(),[&sm](const auto& leg){return sm.particle(leg).color==1;});
                if (s.independent_helicities || check_conditioning)
                    add_helicity_orderings(p,targets,scheduled,serial);
            }
        } catch(const std::exception &error) {
            if (const auto *v=dynamic_cast<const construction_validation_error*>(&error))
                save_checks(stem.string()+".checks.tsv",v->report);
            output(stem.string()+".error.txt")<<error.what()<<'\n';
            std::cerr<<"  Unresolved: "<<error.what()<<std::endl;
            ledger<<target.id<<'\t'<<f.name<<"\tUNRESOLVED\t\t\t\t\t"<<std::endl;
        }
    }
    if (components.size()!=targets.size()) {
        ledger<<f.family_id<<'\t'<<f.name<<"\tINCOMPLETE_FAMILY\t\t\t\t\t"<<std::endl;
        return family_result::failed;
    }
    const auto outcome=skipped ? family_result::skipped_residues : family_result::passed;
    if (s.native_only) return outcome;
    spinas_export_options w;
    w.name=f.name; w.spinas_directory=s.spinas; w.runtime_directory=s.external.runtime_directory;
    w.expected_spin_sums = s.external.expected_spin_sums();
    const auto proj=write_spinas_process(dir/"spinas",sm,components,w);
    if (!proj.complete_helicities || proj.helicities.size()!=f.labeled_helicities)
        throw std::runtime_error("Export is missing labeled helicities");
    write_external_project(proj,sm,s.external);
    auto checked=validate_external_project(proj,s.external);
    auto build=proj.directory/"build";
    for (const auto *name:{"external-configure.log","external-build-calchep.log","external-build-madgraph.log",
         "calchep-comparison.log","calchep-precision.json","calchep-precision.log","calchep-outliers.csv",
         "calchep-chart.csv","madgraph-comparison.log","madgraph-comparison.json"}) {
        if (fs::is_regular_file(build/name)) fs::copy_file(build/name,dir/name);
    }
    ledger<<f.family_id<<'\t'<<f.name<<'\t'<<(checked.passed()?"EXTERNAL_PASS":"EXTERNAL_FAILED")
          <<"\t\t\t\t"<<checked.calchep<<'\t'<<checked.madgraph<<std::endl;
    if (checked.passed()) fs::remove_all(proj.directory);
    return checked.passed() ? outcome : family_result::failed;
}
} // namespace

int main(int argc,char **argv) try {
    const auto s=options(argc,argv);
    if (s.audit_poles) {
        const model catalog(s.root/"models", 2, "SM", 5);
        std::size_t checked = 0, failed = 0, pending = 0;
        for (const auto& entry : catalog.vertices()) {
            if (entry.legs.size() < 4 || entry.legs.size() > 5) continue;
            if (entry.pending_constructive_derivation) {
                ++pending;
                for (const auto& leg : entry.legs) std::cout << leg << ' ';
                std::cout << "  pending a constructive expression\n";
                continue;
            }
            ++checked;
            const auto poles = catalog.nonphysical_denominators(entry.legs, catalog.retrieve_amplitude(entry.legs));
            if (poles.empty()) continue;
            ++failed;
            for (const auto& leg : entry.legs) std::cout << leg << ' ';
            std::cout << "\n";
            for (const auto& pole : poles) std::cout << "    " << pole << '\n';
        }
        std::cout << checked - failed << '/' << checked << " stored amplitudes have only physical pole locations.\n";
        if (pending) std::cout << pending << " additional catalog entries are pending.\n";
        return failed || pending ? 1 : 0;
    }
    const bool use_sewing=!s.retrieve &&
        (s.method==reconstruction_method::automatic || s.method==reconstruction_method::sewing);
    const bool paired=use_sewing && !s.sewing_dir.empty();
    const model sm(paired ? s.sewing_dir : s.root/"models",1,"SM");
    const auto all=audit_inventory(sm);
    std::vector<family> selected;
    bool started=s.start.empty();
    for (const auto &group:all) {
        const auto &f=*group.front();
        if (!s.sector.empty() && f.sector!=s.sector) continue;
        if (s.start==f.family_id || s.start==f.name) started=true;
        if (!started || (!s.family.empty() && s.family!=f.family_id && s.family!=f.name)) continue;
        family matching;
        for (const auto* row : group)
            if (s.case_id.empty() || s.case_id==row->id) matching.push_back(row);
        if (!matching.empty()) selected.push_back(std::move(matching));
    }
    if (selected.empty()) throw std::invalid_argument("No matching five-point family in the selection");
    if (s.list_cases) {
        for (const auto &group : selected) {
            for (const auto *row : group)
                std::cout << row->sector << '\t' << row->name << '\t' << row->id << '\t'
                          << row->particles << '\t' << (row->has_tree ? "tree" : "no tree") << '\n';
        }
        return 0;
    }
    if (s.list) {
        for (const auto &group:selected) {
            const auto &f=*group.front();
            std::cout<<f.sector<<'\t'<<f.name<<'\t'<<f.family_id<<'\t'<<group.size()<<'\t'<<f.labeled_helicities<<'\n';
        }
        return 0;
    }
    // Match once for the entire run. Only retrieval reads the five-point table.
    std::optional<sewing_model> sewing;
    if (paired) {
        const model four(s.sewing_dir,2,"SM");
        if (!sm.is_sewing_cubic() || !four.is_sewing_four_point())
            throw std::invalid_argument("Use the pair generated by hepcat-write-sewing-model.");
        sewing=make_sewing_model(sm,four);
        std::cout<<"Sewing inputs from "<<s.sewing_dir<<'\n';
    } else if (use_sewing) {
        sewing=make_sewing_model(sm);
        std::cout<<"Sewing from SM model 1 alone. Model 2 supplies available residue checks.\n";
    }
    std::optional<model> cuts;
    if (!sewing || (!s.sewing_only && fs::exists(s.root/"models/amps2.mdl")))
        cuts.emplace(s.root/"models",2,"SM",s.retrieve ? 5 : 4);
    else
        std::cout<<"No lower-amplitude catalog loaded. Unavailable residue checks will be marked SKIPPED.\n";
    const model reference(s.external.calchep_model_directory,1,"Feynman");
    fs::create_directories(s.output);
    auto run=s.output/("run-"+std::to_string(std::chrono::system_clock::now().time_since_epoch().count()));
    if (!fs::create_directory(run)) throw std::runtime_error("Output directory already exists");
    auto ledger=output(run/"results.tsv");
    ledger<<"id\tfamily\tstatus\tcomplexity\tleaves\tseconds\tcalchep_exit\tmadgraph_exit\n";
    std::cout<<(s.retrieve ? "SM five-point model validation, " : "SM five-point construction, ")<<selected.size()<<" families, "<<s.external.points
             <<" points per comparison, seed "<<*s.external.seed<<"\nOutput: "<<run<<std::endl;
    std::size_t passed=0, limited=0;
    for (const auto &group:selected) {
        const auto &f=*group.front();
        std::cout<<"\n"<<f.sector<<"   "<<f.name<<"   "<<f.incoming<<" -> "<<f.outgoing<<std::endl;
        try {
            const auto result=run_family(group,s,sm,sewing,cuts,reference,run,ledger);
            passed+=result==family_result::passed;
            limited+=result==family_result::skipped_residues;
        }
        catch(const std::exception &error) {
            output(run/f.family_id/"family-error.txt")<<error.what()<<'\n';
            ledger<<f.family_id<<'\t'<<f.name<<"\tUNRESOLVED_FAMILY\t\t\t\t\t"<<std::endl;
            std::cerr<<error.what()<<std::endl;
        }
    }
    std::cout<<"\n"<<passed<<"/"<<selected.size()<<" families passed "
             <<(s.native_only?"native checks":"native, CalcHEP and MadGraph checks")<<".\n";
    if (limited) std::cout<<limited<<" families saved with skipped residue checks.\n";
    return passed+(!cuts ? limited : 0)==selected.size()?0:1;
} catch (const std::exception &e) { std::cerr<<e.what()<<'\n'; return 2; }
