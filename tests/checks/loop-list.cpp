// Exercise the same public API as a reader. Only this test knows the inventory.
#include "one_loop.hpp"
#include "sm_loop_project.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace hepcat;
using labels = std::vector<std::string>;

namespace {
void require(bool ok, const std::string& failure) {
    if (!ok) throw std::runtime_error(failure);
}
labels words(const std::string& cell) {
    std::istringstream text(cell);
    labels result;
    for (std::string field; text >> field;) result.push_back(field);
    return result;
}
labels columns(const std::string& line) {
    std::istringstream text(line);
    labels result;
    for (std::string cell; std::getline(text, cell, '\t');) result.push_back(cell);
    return result;
}
template<class Fn> void reject(Fn fn) {
    try { fn(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("An unsupported request succeeded");
}
}

int main(int argc, char** argv) try {
    if (argc != 3 && argc != 5)
        throw std::invalid_argument("Supply models inventory [--formulas|--projects|--all-projects NEW_DIR]");
    const model sm(argv[1], 1, "SM", 4);
    require(!construct_one_loop({"e","E"}, model(argv[1], 1)).symbolic().mathematica().empty(),
            "Model with default parameter scope");
    const fs::path inventory(argv[2]);
    const std::string mode = argc == 5 ? argv[3] : "";
    const fs::path output = argc == 5 ? argv[4] : "";
    if (argc == 5) {
        require(mode == "--formulas" || mode == "--projects" || mode == "--all-projects", "Unknown run mode");
        require(fs::create_directories(output), "Please supply a new scratch directory");
    }

    reject([&] { construct_one_loop({"h","A.+" ,"A.-"}, sm); });
    reject([&] { construct_one_loop({"A","A"}, model(argv[1], 3, "QED", 3)); });
    reject([&] { construct_one_loop({"h","bad"}, sm); });
    reject([&] { construct_one_loop({"e","e","A"}, sm); });
    reject([&] { construct_one_loop({"e","E","Z","Z","h"}, sm); });
    reject([&] { construct_one_loop({"h","A","A"}, sm).symbolic("two.AA.finite"); });
    require(!construct_one_loop({"A","h","A"}, sm).symbolic().latex().empty(), "Empty symbolic decay");
    require(!construct_one_loop({"G","G","e","E"}, sm).proper_products(), "Composite branch required");

    require(construct_one_loop({"W+","W-","G","G"}, sm).projections().front().incoming ==
            labels{"G","G","W-","W+"}, "Crossed W charges");
    require(construct_one_loop({"B","Ne","e","t"}, sm).projections().front().incoming ==
            labels{"Ne","e","t","B"}, "Conjugate charged current");
    constexpr auto requested = loop_order::initial_pair;
    reject([&] { construct_one_loop({"e","E"}, sm, requested); });
    require(construct_one_loop({"m","e","M","E"}, sm, requested).projections().front().incoming ==
            labels{"e","m","E","M"}, "Elastic scattering must keep both incident particles");
    const auto compton=construct_one_loop({"A","e","A","E"},sm,requested);
    require(compton.projections().front().incoming==labels{"A","e","A","E"} &&
            compton.projections().front().with_spin("x-t-")=="bosontransfer.A_A.e.x-t-.ew",
            "Compton polarization or beam label");
    require(construct_one_loop({"u","Z","U","A"},sm,requested).projections().at(0).incoming==
            labels{"Z","u","A","U"},"Neutral boson transfer changed incident species");
    require(construct_one_loop({"A","e","W+","Ne"},sm,requested).projections().at(0).incoming==
            labels{"A","e","W+","Ne"},"Outgoing W changed charge");
    reject([&] { construct_one_loop({"h","A","A","A"}, sm, requested); });
    const auto gluon=construct_one_loop({"G","u","A","U"},sm,requested);
    require(gluon.projections().front().incoming==labels{"G","u","A","U"} &&
            gluon.projections().front().with_spin("x-t-")=="gluontransfer.G_A1.u.x-t-.qcd" &&
            !gluon.symbolic().latex().empty(),"Missing incoming gluon projection");
    const auto lepton=construct_one_loop({"u","U","Ne","ne"},sm,requested);
    require(lepton.projections().front().incoming==labels{"u","U","Ne","ne"} &&
            lepton.projections().front().with_spin("-+-+")=="quarkleptons.u.ne.-+-+.ew" &&
            !lepton.symbolic().latex().empty(),"Missing quark annihilation projection");
    const auto weak=construct_one_loop({"b","ne","T","E"},sm,requested);
    require(weak.projections().at(0).incoming==labels{"ne","b","E","T"} &&
            weak.projections().at(0).with_spin("-++-")=="weaktransfer.ne.b.-++-.ew.1" &&
            weak.projections().size()==2,"Mixed charged transfer must retain physical spin slots");
    reject([&] {weak.projections().at(0).with_spin("+++-");});
    const labels inverse{"M","m","e","E"};
    const auto selected = construct_one_loop(inverse, sm, requested);
    require(selected.projections().front().incoming == labels{"m","M","E","e"} &&
            selected.projections().front().key == "ewpair.m.e.-+-+.loop" &&
            sm_loop_project_group(sm,inverse,requested) != sm_loop_project_group(sm,inverse),
            "Inverse massive pair must regenerate its own numerical client");
    const auto process = construct_one_loop({"G","G","Z","h"}, sm);
    require(process.projections().at(0).with_spin("xyth") == "gluonfusion.Zh.xyth.loop",
            "Gluon fusion polarization");
    reject([&] { process.symbolic(0, "LyLh"); });
    require(construct_one_loop({"s","S","b","B"}, sm).projections().at(0).with_spin("++--") ==
            "quarkpair.s.b.++--.qcd.8", "Color or beam changed with spin");
    require(construct_one_loop({"ne","M","Ne","m"},sm,loop_order::initial_pair)
                .projections().at(0).with_spin("-+-+")=="neutraltransfer.ne.M.-+-+.ew",
            "Transfer helicities changed a species");
    require(construct_one_loop({"u","S","U","s"},sm,loop_order::initial_pair)
                .projections().at(0).with_spin("++--")=="quarktransfer.u.S.++--.qcd.8",
            "Quark transfer helicities changed the color or the physical charge");
    for (const auto& process : {labels{"u","d","U","D"},labels{"u","u","U","U"}}) {
        const auto elastic=construct_one_loop(process,sm,requested);
        require(elastic.projections().size()==6 &&
                elastic.projections().back().key.find(".ew.8")!=std::string::npos,
                "Missing crossed weak octet");
    }
    std::set<std::string> groups;
    unsigned spin_count = 0, rates[5] = {};
    unsigned rows = 0, products = 0, samples = 0, extra = 0, exclusions = 0, exports = 0;
    for (const auto* name : {"two-point.tsv","three-point.tsv","four-point.tsv"}) {
        std::ifstream file(inventory / name);
        std::string line;
        require(bool(std::getline(file, line)), "Cannot read " + (inventory / name).string());
        auto header = columns(line);
        while (std::getline(file, line)) {
            const auto values = columns(line);
            std::map<std::string,std::string> row;
            for (std::size_t i = 0; i < header.size(); ++i) row.emplace(header[i], values.at(i));
            const auto& family = row.at("family");
            auto legs = words(family);
            std::reverse(legs.begin(), legs.end());
            try {
                const auto loop = construct_one_loop(legs, sm);
                require(loop.particles() == legs, "Lost input order");
                require(loop.products() == std::stoul(row.at("products")), "Amputated product count");
                if (row.count("proper"))
                    require(loop.proper_products() == std::stoul(row.at("proper")), "Proper product count");
                products += loop.products();
                if (legs.size() == 4 && row.at("role") != "one-adjoint") {
                    const auto& basis = loop.projections().at(0).spin_basis;
                    require(basis.size() == 4, "Missing spin basis");
                    unsigned count = 0;
                    std::vector<bool> seen(loop.projections().size());
                    for (char a : basis[0]) for (char b : basis[1])
                    for (char c : basis[2]) for (char d : basis[3]) {
                        ++count;
                        const std::string spin{a,b,c,d};
                        for (std::size_t i=0; i<seen.size(); ++i) {
                            const auto& p = loop.projections()[i];
                            require(p.spin_basis == basis, "Coupling changed spin axes");
                            if (p.with_spin(spin) == p.key) seen[i] = true;
                        }
                    }
                    require(std::all_of(seen.begin(),seen.end(),[](bool x) { return x; }),
                            "Default projection outside physical spin basis");
                    require(count == std::stoul(row.at("spin_slots")), "Spin count");
                    spin_count += count;
                }
                const auto group = sm_loop_project_group(sm, legs);
                require(!group.empty(), "No numerical project");
                const bool fresh = groups.insert(group).second;
                ++rows;
                auto expected = words(row.at("sample_selector"));
                if (expected == labels{"-"}) {
                    require(row.at("role") == "one-adjoint", "Unexpected structural zero");
                    expected = {"single-adjoint-color-exclusion"};
                    require(loop.symbolic().plain_text() == "0", "Color trace");
                    ++exclusions;
                } else samples += expected.size();
                require(expected.size() <= loop.projections().size(), "Projection count");
                extra += loop.projections().size() - expected.size();
                std::set<std::string> keys;
                for (const auto& projection : loop.projections())
                    require(keys.insert(projection.key).second, "Duplicate projection " + projection.key);
                for (std::size_t i = 0; i < expected.size(); ++i) {
                    const auto& p = loop.projections()[i];
                    require(p.key == expected[i], "Expected " + expected[i] + ", got " + p.key);
                    if (mode == "--formulas" && p.key != "single-adjoint-color-exclusion") {
                        auto value = loop.symbolic(i);
                        std::ofstream out(output / (p.key + ".wl"));
                        out << value.mathematica() << '\n';
                        out.close();
                        require(bool(out), "Write error for " + p.key);
                        std::cout << rows << ' ' << p.key << std::endl;
                    }
                }
                if (mode == "--all-projects" || (mode == "--projects" && fresh)) {
                    const auto dir = output / std::to_string(rows);
                    std::cout << rows << '\t' << family << '\t' << group << std::endl;
                    loop.write_spinas(dir);
                    for (const auto* f : {"process.tsv","integration.json","run_spinas.py","run.cpp","CMakeLists.txt"})
                        require(fs::file_size(dir / f) != 0, std::string("Missing ") + f);
                    std::ifstream manifest(dir / "process.tsv");
                    std::set<std::string> published;
                    std::string record;
                    std::getline(manifest, record);
                    while (std::getline(manifest, record)) {
                        const auto fields = columns(record);
                        require(fs::is_regular_file(dir / fields.at(4) / "run.cpp"), "Missing client");
                        published.insert(fields.at(2));
                    }
                    for (const auto& k : keys)
                        require(published.count(k), "Projection omitted from manifest: " + k);
                    std::ifstream info(dir / "integration.json");
                    const std::string data(std::istreambuf_iterator<char>(info), {});
                    const bool available = data.find("\"available\"") != data.npos;
                    require(available == fs::is_regular_file(dir / "run_hosts.py"), "Incomplete host export");
                    if (available) ++rates[legs.size()];
                    std::cout << "host " << rows << ' ' << (available ? "yes " : "no ") << family << std::endl;
                    if (exports++ == 0) reject([&] { loop.write_spinas(dir); });
                    // Only delete the fresh, successfully checked project we created above.
                    fs::remove_all(dir);
                }
            } catch (const std::exception& e) { throw std::runtime_error(family + ": " + e.what()); }
        }
    }
    if (mode == "--all-projects") {
        std::cout << rates[3] << " decay and " << rates[4] << " scattering host exports\n";
        require(!rates[2] && rates[3] == 34 && rates[4] == 291, "Integrated coverage changed");
    }
    std::cout << rows << " families including controls, " << products << " products, " << spin_count << " four-point spin slots, "
              << samples << " projections, " << extra << " additional components, " << exclusions << " additional color zeros, "
              << groups.size() << " project groups, " << exports << " exported\n";
    require(rows == 441 && products == 39932 && spin_count == 4467 && samples == 487 && extra == 302 && exclusions == 37, "Incomplete inventory");
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
