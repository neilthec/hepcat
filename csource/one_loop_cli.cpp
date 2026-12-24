#include "sm_real_emission.hpp"
#include "sm_yukawa.hpp"
#include "one_loop.hpp"
#include "sm_loop_monte_carlo.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) try {
    const char* usage =
        "Usage: hepcat-loop MODELS PARTICLE PARTICLE [PARTICLE ...] [--list]\n"
        "       [--format plain|latex|mathematica] [--projection KEY] [--spin STATE]\n"
        "       [--formulas NEW_DIR] [--spinas NEW_DIR [--require-crossing]]\n"
        "       hepcat-loop MODELS --yukawa-formulas PAIR_OR_h QUARK MU_GEV NEW_DIR\n"
        "Use all-incoming labels for model 1. For example: hepcat-loop models h A A\n";
    const auto yukawa_scale=[](const std::string& arg) {
        std::size_t n=0;
        const auto scale=std::stold(arg,&n);
        if (n!=arg.size()) throw std::invalid_argument("Invalid Yukawa scale");
        return scale;
    };
    if (argc==7 && std::string(argv[2])=="--yukawa-formulas") {
        using namespace hepcat::sm_loop;
        const hepcat::model sm(argv[1],1,"SM",4);
        const std::string pair=argv[3],field=argv[4];
        const auto y=running_yukawas::at(sm,yukawa_scale(argv[5]));
        const std::filesystem::path dst=argv[6];
        if (!std::filesystem::create_directories(dst))
            throw std::invalid_argument("Select a new output directory");
        auto write=[&](const std::string& name,const hepcat::amp_expression& f) {
            std::ofstream tex(dst/(name+".tex")),wl(dst/(name+".wl"));
            tex<<f.latex_compact()<<'\n';
            wl<<f.mathematica_compact()<<'\n';
            if (!tex.flush() || !wl.flush()) throw std::runtime_error("Cannot save Yukawa formulas");
        };
        auto save=[&](const std::string& stem,const yukawa_qcd_expression& f) {
            write(stem+".born",f.tree);
            write(stem+".qcd",f.qcd);
        };
        if (pair=="h") {
            for (int h:{-1,1}) save(h<0?"mm":"pp",sew_scalar_decay_qcd(sm,field,h,h,y));
        } else save("all-spins",sew_boson_pair_qcd(sm,pair,field,y));
        std::ofstream out(dst/"yukawa.tsv");
        out<<"field\tmu_GeV\talpha_s_mu\tkinetic_GeV\trunning_GeV\tratio\tdelta\n"<<std::setprecision(17);
        for (const auto& [name,q]:y.quarks)
            out<<name<<'\t'<<y.scale<<'\t'<<y.alpha_s<<'\t'<<q.kinetic<<'\t'<<q.kinetic*q.ratio
               <<'\t'<<q.ratio<<'\t'<<q.delta<<'\n';
        if (!out.flush()) throw std::runtime_error("Cannot write running mass inputs");
        return 0;
    }
    // Internal entry point used by the host builder. The four labels
    // below have already been crossed by the model-1 projection.
    if ((argc==9 || argc==11) && std::string(argv[2])=="--real-emission") {
        const hepcat::model sm(argv[1],1,"SM",4);
        const std::vector<std::string> legs{argv[3],argv[4],argv[5],argv[6]};
        if (argc==9) hepcat::sm_loop::write_real_emission(sm,legs,argv[7],argv[8]);
        else {
            if (std::string(argv[7])!="G" || std::string(argv[9])!="--yukawa-scale")
                throw std::invalid_argument("Use --yukawa-scale with real gluon emission");
            auto y=hepcat::sm_loop::running_yukawas::at(sm,yukawa_scale(argv[10]));
            hepcat::sm_loop::write_real_emission(y.vertices(sm),legs,argv[7],argv[8]);
        }
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc < 4) throw std::invalid_argument(usage);
    bool list = false, require_crossing = false;
    std::string format, key, spin, formulas, project;
    std::vector<std::string> legs;
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--list") list = true;
        else if (arg == "--require-crossing") require_crossing = true;
        else if (arg == "--format" || arg == "--projection" || arg == "--spinas" ||
                 arg == "--formulas" || arg == "--spin") {
            if (++i == argc || !argv[i][0]) throw std::invalid_argument(usage);
            if (arg == "--format") format = argv[i];
            else if (arg == "--projection") key = argv[i];
            else if (arg == "--spin") spin = argv[i];
            else if (arg == "--formulas") formulas = argv[i];
            else project = argv[i];
        } else if (arg.rfind("--", 0) == 0) throw std::invalid_argument(usage);
        else legs.push_back(arg);
    }
    if (require_crossing && (legs.size() != 4 || project.empty()))
        throw std::invalid_argument("--require-crossing needs four all-incoming labels and --spinas NEW_DIR");
    if (!formulas.empty() && (!key.empty() || !spin.empty()))
        throw std::invalid_argument("--formulas writes the complete default set. Use --format to print one projection.");
    if (format.empty() && !list && ((project.empty() && formulas.empty()) || !key.empty() || !spin.empty()))
        format = "plain";
    if (!format.empty() && format != "plain" && format != "latex" && format != "mathematica")
        throw std::invalid_argument(usage);
    const hepcat::model sm(argv[1], 1, "SM", 4);
    const auto loop = hepcat::construct_one_loop(legs, sm);
    if (!project.empty() && legs.size() == 4) {
        const auto physical = hepcat::sm_loop::integration_legs(sm, legs);
        if (physical.empty()) {
            if (require_crossing)
                throw std::invalid_argument("No default integration host is available for this family.");
        } else {
            const bool match = std::is_permutation(legs.begin(), legs.begin()+2, physical.begin());
            std::cerr << "Default integration process " << physical[0] << ' ' << physical[1]
                      << " -> " << physical[2] << ' ' << physical[3] << ".\n";
            if (!match) {
                if (require_crossing)
                    throw std::invalid_argument("The default integration beams differ from the first two labels.");
                std::cerr << "Warning: the first two labels differ from the integration beams. "
                             "This family export uses a different crossing.\n";
            }
        }
    }
    std::cerr << loop.products() << " amputated sewing products, " << loop.proper_products()
              << " proper. Formula labels give the canonical all-incoming order.\n";
    bool found = false;
    for (std::size_t i = 0; i < loop.projections().size(); ++i) {
        const auto& p = loop.projections()[i];
        if (!key.empty() && key != p.key) continue;
        found = true;
        auto& labels = list && format.empty() ? std::cout : std::cerr;
        labels << (spin.empty() ? p.key : p.with_spin(spin)) << '\t';
        for (const auto& leg : p.incoming) labels << leg << ' ';
        if (list && !p.spin_basis.empty()) {
            labels << '\t';
            for (const auto& states : p.spin_basis) labels << '[' << states << ']';
        }
        labels << '\n';
        if (!format.empty()) {
            const auto result = spin.empty() ? loop.symbolic(i) : loop.symbolic(i, spin);
            std::cout << (format == "plain" ? result.plain_text() :
                          format == "latex" ? result.latex() : result.mathematica()) << '\n';
        }
    }
    if (!found) throw std::invalid_argument("Unknown projection for this process. Use --list.");
    if (!std::cout) throw std::runtime_error("Formula output failed");
    if (!formulas.empty()) loop.write_formulas(formulas);
    if (!project.empty()) {
        loop.write_spinas(project);
        std::cerr << "SPINAS family written to " << project
                  << ". See process.tsv for the crossing and integration.json for rate availability.\n";
    }
} catch (const std::exception& e) {
    std::cerr << "hepcat-loop: " << e.what() << '\n';
    return 1;
}
