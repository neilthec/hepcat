#include "sm_ww_real.hpp"
#include "sewing_model.hpp"
#include <fstream>
#include <stdexcept>

namespace hepcat::sm_loop {

std::vector<spinas_component> sew_ww_real(const model& sm, const std::string& beam) {
    const auto& f = sm.particle(beam);
    if (f.name != beam || f.spin2 != 1 || f.color != 1 || f.mass == "0" ||
        f.name == sm.antiparticle(beam))
        throw std::invalid_argument("Expected a massive charged lepton beam");

    const auto sewing = make_sewing_model(sm);
    std::vector<spinas_component> result;
    for (const auto* photon : {"A.+", "A.-"}) {
        // Both final charges cross into the analytic, all-incoming expression.
        std::vector<std::string> legs{beam, sm.antiparticle(beam), "W+", "W-", photon};
        std::size_t terms = 0;
        auto tree = generation::sew_matched_trees(sewing.blocks, legs, terms);
        if (!terms)
            throw std::invalid_argument("No tree support for W-pair radiation");
        result.push_back({std::move(legs), std::move(tree)});
    }
    return result;
}

spinas_project write_ww_real_spinas(const model& sm, const std::string& beam,
                                   const std::filesystem::path& directory,
                                   spinas_export_options options) {
    if (options.incoming != std::array<std::size_t,2>{0,1} || !options.fixed_helicities.empty())
        throw std::invalid_argument("W-pair radiation requires both final photon helicities");
    if (options.name.empty()) options.name = "ww_real";
    const auto family = sew_ww_real(sm, beam);
    const auto files = [&](const spinas_component& row, const std::string& extension) {
        const std::string base = row.particles.back() == "A.+" ? "plus" : "minus";
        return directory / (base + extension);
    };
    if (!options.overwrite)
        for (const auto& row : family)
            for (const auto* ext : {".wl", ".tex"})
                if (std::filesystem::exists(files(row,ext)))
                    throw std::runtime_error("W-pair symbolic output already exists");

    const auto project = write_spinas_process(directory, sm, family, options);
    for (const auto& row : family) {
        auto write = [&](const std::string& extension, const std::string& text) {
            std::ofstream out;
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.open(files(row,extension));
            out << text << '\n';
            out.close();
        };
        write(".wl", row.expression.mathematica());
        write(".tex", row.expression.latex());
    }
    return project;
}
} // namespace hepcat::sm_loop
