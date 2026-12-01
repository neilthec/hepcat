// Check external-label transport using the original on-shell model vertices.
// The reduced numerator plus its saved remainder must recover the raw diagram
// at ordinary external kinematics, including its sign and pole denominators.
#include "amplitude.hpp"
#include "generation_sew.hpp"
#include <iostream>

using namespace hepcat;
int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Supply the model directory");
    model vertices(argv[1],3);
    std::vector<std::string> legs{"e","E","A.+","A.+","A.+","A.+","A.+","A.+"};
    auto plans = generation::diagram_plans(vertices,legs);
    amplitude generated(legs,vertices,generation_references::physical);
    generated.generate_diagrams(2);
    if (plans.size() != 720 || generated.diagrams().size() != plans.size())
        throw std::runtime_error("Labeled tree inventory changed");
    identity_check_options checks;
    checks.seed = 641321;
    checks.samples = 8;
    for (std::size_t i : {0, 127, 439, 719}) {
        const auto& row = generated.diagrams()[i];
        Algebra a(&vertices.algebra());
        const auto original = generation::sew(a, vertices, legs, plans.at(i), false, true, true);
        const auto prepared = validation_detail::import_expression(a,row.expression);
        const auto rest = validation_detail::import_expression(a,row.expression,true);
        amp_expression before(a,original,generated.external_masses());
        amp_expression after(a,a.add({prepared,rest}),generated.external_masses());
        if (!before.check_identity(after,checks).passed())
            throw std::runtime_error("Signed off-cut continuation failed for diagram " + std::to_string(i+1));
    }
    std::cout << "Checked transported numerators and remainders against raw labeled trees.\n";
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
