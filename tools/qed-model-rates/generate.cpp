// Generate one compilable C++ data module per actual model and charged-pair family.
// The public model reader resolves parameters and parses every stored expression.
// Preserve its explicit sums, products, integer powers and complete LegOrbit metadata.
#include "format.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unordered_map>
using namespace hepcat;
using qed_rate::Opcode;
struct emitter {
    const Algebra &a;
    const validation::parameters &params;
    std::vector<int> words;
    std::vector<long double> constants;
    std::unordered_map<Id, int> ids;
    int mask(Id x) {
        auto &n = a.node(x);
        if (n.head == "Mom")
            return mask(n.args.at(0));
        if (n.head == "Multiparticle" || n.head == "Mandelstahm" || n.head == "Plus") {
            int m = 0;
            for (auto i : n.args) {
                int bit = mask(i);
                if (m & bit)
                    throw std::runtime_error("Repeated momentum " + a.format(x));
                m |= bit;
            }
            return m;
        }
        int l = a.leg(x);
        if (l < 1 || l > 9)
            throw std::runtime_error("Unexpected momentum " + a.format(x));
        return 1 << (l - 1);
    }
    int endpoint(Id id) {
        const auto &ep = a.node(id);
        if (ep.head != "Spinor" || ep.args.size() != 3)
            throw std::runtime_error("Unexpected spinor " + a.format(id));
        auto type = a.node(ep.args[0]).head, chir = a.node(ep.args[1]).head;
        if (type != "\"Spin\"" && type != "\"Helicity\"" && type != "\"Polarization\"")
            throw std::runtime_error("Unexpected endpoint " + a.format(id));
        if (chir != "\"Angle\"" && chir != "\"Square\"")
            throw std::runtime_error("Unexpected chirality");
        return 4 * (a.leg(ep.args[2]) - 1) + 2 * (type == "\"Polarization\"") +
               (chir == "\"Angle\"");
    }
    bool kinetic(Id id) {
        const auto &n = a.node(id);
        if (n.head == "SpinorChain" || n.head == "Mandelstahm" || n.head == "PropDen" ||
            n.head == "MomProd" || n.head == "Mass")
            return true;
        return std::any_of(n.args.begin(), n.args.end(), [&](Id c) { return kinetic(c); });
    }
    int compile(Id id) {
        if (auto it = ids.find(id); it != ids.end())
            return it->second;
        const auto &n = a.node(id);
        Opcode op;
        std::vector<int> v;
        if (n.head == "Plus" || n.head == "Times") {
            op = n.head == "Plus" ? Opcode::add : Opcode::multiply;
            for (auto child : n.args)
                v.push_back(compile(child));
        } else if (n.head == "SpinorChain") {
            op = Opcode::chain;
            v.push_back(endpoint(n.args.front()));
            v.push_back(endpoint(n.args.back()));
            for (size_t j = 1; j + 1 < n.args.size(); ++j)
                v.push_back(mask(n.args[j]));
        } else if (n.head == "PropDen" || n.head == "Mandelstahm") {
            op = Opcode::invariant;
            int pole_mass = 0;
            if (n.head == "PropDen") {
                auto mass = validation::evaluate_scalar(a, n.args.at(1), params);
                if (mass != validation::complex(0) && mass != validation::complex(1))
                    throw std::runtime_error("Expected a massless or unit-mass QED propagator");
                pole_mass = static_cast<int>(mass.real());
            }
            v = {n.head == "PropDen" ? mask(n.args.at(0)) : mask(id), pole_mass};
        } else if (n.head == "MomProd") {
            op = Opcode::dot;
            v = {mask(n.args.at(0)), mask(n.args.at(1))};
        } else if (n.head == "Power" && kinetic(n.args.at(0))) {
            mpq_class q;
            if (!a.number(n.args.at(1), q) || q.get_den() != 1)
                throw std::runtime_error("Unsupported exponent");
            op = Opcode::power;
            v = {compile(n.args.at(0)), int(q.get_num().get_si())};
        } else {
            auto value = validation::evaluate_scalar(a, id, params);
            if (value.imag() != 0)
                throw std::runtime_error("Non-real model constant");
            auto it = std::find(constants.begin(), constants.end(), value.real());
            v = {int(it - constants.begin())};
            if (it == constants.end())
                constants.push_back(value.real());
            op = Opcode::constant;
        }
        int slot = ids.size();
        ids.emplace(id, slot);
        words.push_back(static_cast<int>(op));
        words.push_back(v.size());
        words.insert(words.end(), v.begin(), v.end());
        return slot;
    }
};
void write_words(std::ostream &f, const std::vector<int> &v) {
    for (size_t i = 0; i < v.size(); ++i) {
        if (i % 20 == 0)
            f << "\n";
        f << v[i] << ",";
    }
    f << "\n";
}
int main(int argc, char **argv) try {
    if (argc != 4 && argc != 6)
        throw std::invalid_argument("generate MODEL_DIR MODEL_NUMBER DEST [LEGS PAIRS]");
    int m = std::stoi(argv[2]);
    if (m != 4 && m != 5)
        throw std::invalid_argument("Expected QED model 4 or 5");
    // Loading only up to the requested leg count also permits a quick four-leg example.
    int requested_legs = argc == 6 ? std::stoi(argv[4]) : 0,
        requested_pairs = argc == 6 ? std::stoi(argv[5]) : 0;
    if (argc == 6 && (requested_legs < 4 || requested_legs > 9 || requested_pairs < 1 ||
                      2 * requested_pairs > requested_legs))
        throw std::invalid_argument("Unsupported requested process");
    model catalog(argv[1], m, "", requested_legs ? requested_legs : 9);
    auto params = validation::model_parameters(catalog, {{"EE", 1.L / 3}, {"Me", 1}});
    auto &a = catalog.algebra();
    for (int n = 4; n <= 9; ++n)
        for (int k = 1; 2 * k <= n; ++k) {
            if (requested_legs && (n != requested_legs || k != requested_pairs))
                continue;
            std::vector<int> data;
            std::vector<long double> constants;
            int photons = n - 2 * k;
            for (int neg = 0; neg <= photons; ++neg) {
                auto it = std::find_if(
                    catalog.vertices().begin(), catalog.vertices().end(), [&](auto &row) {
                        return int(row.legs.size()) == n &&
                               std::count(row.legs.begin(), row.legs.end(), "E") == k &&
                               std::count(row.legs.begin(), row.legs.end(), "A.-") == neg;
                    });
                if (it == catalog.vertices().end())
                    throw std::runtime_error("Missing stored helicity");
                auto &row = *it;
                std::vector<std::string> order;
                if (k == 2)
                    order = {"e", "E", "E", "e"};
                else
                    for (int i = 0; i < k; ++i) {
                        order.push_back("e");
                        order.push_back("E");
                    }
                for (int i = 0; i < photons; ++i)
                    order.push_back(i + neg >= photons ? "A.-" : "A.+");
                if (order != row.legs)
                    throw std::runtime_error("Unexpected stored leg order");
                const auto &r = a.node(row.expression);
                std::vector<int> groups, rules;
                Id common = row.factor, kernel = row.expression;
                if (r.head == "ModelLegOrbit") {
                    for (Id group : a.node(r.args.at(1)).args) {
                        const auto &g = a.node(group);
                        int mask = 0;
                        for (Id leg : g.args)
                            mask |= 1 << (a.leg(leg) - 1);
                        groups.push_back(g.head == "OrbitAlternating" ? -mask : mask);
                    }
                    for (Id rule : a.node(r.args.at(2)).args) {
                        const auto &z = a.node(rule);
                        emitter helper{a, params};
                        rules.insert(rules.end(),
                                     {int(z.head == "OrbitAngle"), a.leg(z.args[0]) - 1,
                                      a.leg(z.args[1]) - 1,
                                      z.args.size() == 3 ? helper.mask(z.args[2]) : 0});
                    }
                    common = r.args.at(3);
                    kernel = r.args.at(4);
                }
                data.push_back(groups.size());
                data.insert(data.end(), groups.begin(), groups.end());
                data.push_back(rules.size() / 4);
                data.insert(data.end(), rules.begin(), rules.end());
                for (int part = 0; part < 2; ++part) {
                    emitter gen{a, params};
                    gen.constants = constants;
                    int out = gen.compile(part ? kernel : common);
                    if (!part && r.head == "ModelLegOrbit") {
                        int factor = gen.compile(row.factor);
                        int next = gen.ids.size();
                        gen.words.insert(gen.words.end(),
                                         {static_cast<int>(Opcode::multiply), 2, out, factor});
                        out = next;
                    }
                    constants = std::move(gen.constants);
                    data.insert(data.end(), {int(gen.words.size()), out});
                    data.insert(data.end(), gen.words.begin(), gen.words.end());
                }
            }
            std::string name = std::string(argv[3]) + "/" + std::to_string(n) + "-" +
                               std::to_string(k) + "-" + std::to_string(m) + ".cpp";
            std::ofstream f(name);
            f << "// QED model " << m << ", " << n << " external legs, " << k
              << " charged pairs.\n";
            f << "extern \"C\" {\nextern const int model_words[] = {";
            write_words(f, data);
            f << "};\nextern const long double model_constants[] = {\n";
            for (auto c : constants)
                f << std::setprecision(21) << c << "L,\n";
            f << "};\n}\n";
            if (!f)
                throw std::runtime_error("Cannot write output");
            std::cerr << name << " " << data.size() << " words\n";
        }
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
