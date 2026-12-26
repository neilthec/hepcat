// An odd exchange of identical fermions changes a signed residue even
// when the squared amplitude is unchanged. Test both charge orientations.
#include "hepcat.hpp"
#include "sewing_blocks.hpp"
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace hepcat;

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Expected a model directory");
    const model sm(argv[1], 1, "SM");
    const model cubics(argv[1], 1, "SM", 3);
    const auto sewing = make_sewing_model(sm);
    identity_check_options probe;
    probe.seed = 9122637;
    probe.samples = 4;
    for (const auto& legs : std::vector<std::vector<std::string>>{
             {"M", "Nm", "W-", "nm", "nm"}, {"Nm", "Nm", "W+", "m", "nm"}}) {
        std::size_t trees = 0;
        const auto sub = generation::sew_matched_trees(sewing.blocks, legs, trees);
        if (!trees || sub.plain_text() == "0")
            throw std::logic_error("Missing fermion factor");
        const auto lower = cubics.with_factorization_amplitude(legs, sub);
        const auto stored = lower.retrieve_amplitude(legs);
        const auto comparison = sub.check_identity(stored, probe);
        if (!comparison.passed() || comparison.compared != probe.samples)
            throw std::logic_error("Changed the signed lower amplitude: " + comparison.detail);
        if (lower.vertices().size() != cubics.vertices().size() + 1)
            throw std::logic_error("Insertion changed the source table");

        auto reordered = legs;
        std::swap(reordered[0], reordered[2]);
        try {
            lower.with_factorization_amplitude(reordered, sub);
            throw std::logic_error("Accepted a duplicate factor");
        } catch (const std::invalid_argument&) {}
        try {
            cubics.with_factorization_amplitude(reordered, sub);
            throw std::logic_error("Accepted a mismatched mass order");
        } catch (const std::invalid_argument&) {}
    }
    std::cout << "PASS: signed factors with identical neutrinos and antineutrinos\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
