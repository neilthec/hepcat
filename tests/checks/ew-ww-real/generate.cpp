// Build target hepcat-ww-real then run it with models e OUTPUT_DIR.
#include "sm_ww_real.hpp"
#include "amplitude.hpp"
#include "sm_ww_real_phase.hpp"
#include <iostream>
#include <stdexcept>

namespace {

void check(const hepcat::model& sm,const std::string& beam,const std::filesystem::path& dir) {
    // First form the family with only the elementary constructive interactions.
    const auto family = hepcat::sm_loop::sew_ww_real(sm, beam);
    if (family.size()!=2) throw std::runtime_error("Incomplete helicity family");
    const hepcat::model reference(std::filesystem::canonical(dir).parent_path() /
                                  "tests/reference-models/calchep", 1, "Feynman");
    hepcat::validation_options opt;
    opt.points = 64;
    opt.seed = 20261221;
    opt.workers = 1;
    for (const auto& item : family) {
        if (item.expression.latex().empty() || item.expression.mathematica().empty())
            throw std::runtime_error("Missing symbolic radiation formula");
        hepcat::amplitude audit(item.particles, sm);
        audit.set_feynman_model(reference);
        const auto row = audit.screen_feynman(item.expression,opt);
        if (row.status != hepcat::check_outcome::pass || !row.nonzero ||
            row.compared != opt.points || row.failures)
            throw std::runtime_error(item.particles.back()+" signed comparison failed. "+row.detail);
        std::cout << beam << ' ' << item.particles.back() << " signed comparisons " << row.compared << '\n';
    }

    // The Jacobian is linear in r when the final mass vanishes.
    // At r=1/2 it equals the mean over r. The angular volume is 8 pi.
    const long double pi = std::acos(-1.L), energy=500;
    const auto p = hepcat::sm_loop::radiative_pair(0.L,0.L,energy,0.5L,0.2L,-0.3L,1.L);
    const auto exact = energy*energy/(256*pi*pi*pi);
    if (!(std::abs(8*pi*p.jacobian/exact-1)<1.e-14L))
        throw std::runtime_error("Incorrect massless phase space volume");
}

} // namespace

int main(int argc, char** argv) try {
    if (argc != 4) throw std::invalid_argument("Use hepcat-ww-real models BEAM OUTPUT_DIR or --check");
    const hepcat::model sm(argv[1],1,"SM",4);
    if (std::string(argv[3])=="--check") {
        check(sm,argv[2],argv[1]);
        return 0;
    }
    const auto p = hepcat::sm_loop::write_ww_real_spinas(sm,argv[2],argv[3]);
    if (!p.complete_helicities || p.helicities.size()!=2 ||
        p.pdgs != std::vector<int>{sm.particle(argv[2]).pdg,-sm.particle(argv[2]).pdg,-24,24,22} ||
        p.normalization != 0.25)
        throw std::runtime_error("Incorrect real-photon coverage, crossing or normalization");
    std::cout << "Exported both photon helicities to " << p.directory << '\n';
    for (std::size_t i=0;i<p.parameter_names.size();++i)
        std::cout << i << " " << p.parameter_names[i] << " " << p.parameter_defaults[i] << '\n';
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
