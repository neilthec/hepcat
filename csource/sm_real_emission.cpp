#include "sm_real_emission.hpp"
#include "sewing_model.hpp"
#include "sm_linked_spinas.hpp"
#include <iomanip>

namespace hepcat::sm_loop {
spinas_project write_real_emission(const model& sm,const std::vector<std::string>& physical,
                                   const std::string& radiation,const std::filesystem::path& output) {
    if (sm.is_feynman() || physical.size()!=4 || (radiation!="A" && radiation!="G"))
        throw std::invalid_argument("Use four physical labels, an elementary model and A or G");
    std::vector<std::vector<std::string>> rows(1);
    auto labels=physical;
    labels.push_back(radiation);
    for (std::size_t i=0;i<labels.size();++i) {
        const auto& name=labels[i];
        if (name=="A" || name=="G") {
            auto other=rows;
            for (auto& r:rows) r.push_back(name+".+");
            for (auto& r:other) r.push_back(name+".-");
            rows.insert(rows.end(),other.begin(),other.end());
        } else {
            const auto field=i<2?name:sm.antiparticle(name);
            for (auto& r:rows) r.push_back(field);
        }
    }
    const auto input=make_sewing_model(sm);
    std::vector<spinas_component> amplitudes;
    for (const auto& r:rows) {
        std::size_t terms=0;
        auto tree=generation::sew_matched_trees(input.blocks,r,terms);
        if (!terms) throw std::invalid_argument("Missing real-emission tree for "+radiation);
        amplitudes.push_back({r,std::move(tree)});
    }
    spinas_export_options opt;
    opt.stable_radiation=true;
    opt.name=radiation=="A"?"hc_photon":"hc_gluon";
    const auto result=write_spinas_process(output,sm,amplitudes,opt);
    if (!result.complete_helicities || !result.symmetry_factor)
        throw std::runtime_error("Incomplete emitted spin sum");
    // amp2 includes identical daughters. The caller integrates labeled
    // phase space and supplies the symmetry factor once, at the end.
    auto wrapper=linked::file(output/"weight.cpp");
    wrapper<<"#include \"process.hpp\"\n"
           <<"extern \"C\" long double "<<opt.name<<"_value(const long double p[5][4]) {\n"
           <<"    static thread_local hepcat_generated::"<<opt.name<<" a;\n"
           <<"    decltype(a)::Momenta momenta{};\n"
           <<"    for(unsigned i=0;i<5;++i) for(unsigned j=0;j<4;++j) momenta[i][j]=p[i][j];\n"
           <<"    a.set_widths_enabled(false);\n    a.set_momenta(momenta);\n"
           <<"    return a.amp2() / "<<std::setprecision(17)<<result.symmetry_factor<<"L;\n}\n";
    auto manifest=linked::file(output/"trees.tsv");
    manifest<<"all_incoming\tmathematica\n";
    unsigned i=0;
    for (const auto& row:amplitudes) {
        const auto file="real-"+std::to_string(++i)+".wl";
        linked::file(output/file)<<row.expression.mathematica_compact()<<'\n';
        for (auto& name:row.particles) manifest<<name<<' ';
        manifest<<'\t'<<file<<'\n';
    }
    return result;
}
} // namespace hepcat::sm_loop
