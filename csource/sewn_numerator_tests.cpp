#include "amplitude.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace hepcat;

int main(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("Supply the constructive and Feynman model directories");
    model vertices(argv[1],1,"SM"), feynman(argv[2],1,"SM");
    // Exercise the lower-amplitude block reducer independently of matched sewing.
    const auto lower = model(argv[1],2,"SM",4).without_sewing_flags();
    struct example {
        std::vector<std::string> legs;
        std::size_t max_score;
        std::string reduction;
    };
    const std::vector<example> cases{
        {{"b","B","A.+","A.+"}, 1, "SingleSpinorNumerator"},
        {{"b","B","A.-","G.-"}, 1, "SingleSpinorNumerator"},
        {{"b","B","G.+","G.+"}, 2, "SingleSpinorNumerator"},
        {{"u","U","e","E"}, 16, "ModelCouplingReduction"},
        {{"e","E","l","L"}, 16, "CompactFermionPoles"},
        {{"e","E","W+","W-"}, 38, "CompactFermionPoles"}
    };
    construct_options settings;
    settings.method = reconstruction_method::sewing;
    settings.workers = 1;
    settings.validation.seed = 619015;
    settings.validation.points = 10000;
    for (const auto& test : cases) {
        amplitude process(test.legs,vertices,lower,feynman);
        const auto& result = process.construct(settings);
        const auto& route = process.last_factorization().route;
        const auto& validation = process.last_construction().validation;
        if (result.complexity() > test.max_score || route.find(test.reduction) == std::string::npos ||
            !lower.nonphysical_denominators(test.legs,result).empty() || !validation.passed())
            throw std::runtime_error("Unexpected sewn numerator, score or pole on " + route);
        for (const auto& kind : {"FinalReduction","Feynman"}) {
            auto row = std::find_if(validation.numerical.begin(), validation.numerical.end(),
                [&](const numerical_check& probe) { return probe.kind == kind; });
            if (row == validation.numerical.end() || row->compared != settings.validation.points ||
                !row->nonzero || row->failures || row->status != check_outcome::pass)
                throw std::runtime_error(std::string("Missing signed comparison: ") + kind);
        }
        for (const auto& leg : test.legs) std::cout << leg << ' ';
        std::cout << "score " << result.complexity() << ", " << route << '\n';
    }
}
