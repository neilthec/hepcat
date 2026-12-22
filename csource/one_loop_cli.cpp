#include "sm_real_emission.hpp"
#include "one_loop.hpp"
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) try {
    const char* usage =
        "Usage: hepcat-loop MODELS PARTICLE PARTICLE [PARTICLE ...] [--list]\n"
        "       [--format plain|latex|mathematica] [--projection KEY] [--spin STATE]\n"
        "       [--formulas NEW_DIR] [--spinas NEW_DIR]\n"
        "Use all-incoming labels for model 1. For example: hepcat-loop models h A A\n";
    // Internal entry point used by the host builder. The four labels
    // below have already been crossed by the model-1 projection.
    if (argc==9 && std::string(argv[2])=="--real-emission") {
        const hepcat::model sm(argv[1],1,"SM",4);
        hepcat::sm_loop::write_real_emission(sm,{argv[3],argv[4],argv[5],argv[6]},argv[7],argv[8]);
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc < 4) throw std::invalid_argument(usage);
    bool list = false;
    std::string format, key, spin, formulas, project;
    std::vector<std::string> legs;
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--list") list = true;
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
    if (!formulas.empty() && (!key.empty() || !spin.empty()))
        throw std::invalid_argument("--formulas writes the complete default set. Use --format to print one projection.");
    if (format.empty() && !list && ((project.empty() && formulas.empty()) || !key.empty() || !spin.empty()))
        format = "plain";
    if (!format.empty() && format != "plain" && format != "latex" && format != "mathematica")
        throw std::invalid_argument(usage);
    const hepcat::model sm(argv[1], 1, "SM", 4);
    const auto loop = hepcat::construct_one_loop(legs, sm);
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
