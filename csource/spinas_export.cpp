#include "spinas_export.hpp"
#include "numerical_plan.hpp"
#include "numerical_archive.hpp"
#include "spinas_spin_cost.hpp"
#include "spinas_helicity_pairs.hpp"
#include "spinas_open_current.hpp"
#include "reduce.hpp"
#include "validation_numeric.hpp"
#include "validation_color.hpp"
#include "color_basis.hpp"
#include "chart_scalar.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

namespace hepcat {
namespace {
namespace fs = std::filesystem;
using ints = std::vector<int>;
using strings = std::vector<std::string>;
std::string join(const strings& items, const std::string& delimiter) {
    std::string result;
    for (std::size_t i = 0; i < items.size(); ++i) {
        if (i)
            result += delimiter;
        result += items[i];
    }
    return result;
}
std::string literal(long double value) {
    if (!std::isfinite(value))
        throw std::invalid_argument("nonfinite numeric default in SPINAS export");
    std::ostringstream stream;
    stream << std::scientific << std::setprecision(std::numeric_limits<long double>::max_digits10) << value
           << 'L';
    return stream.str();
}
std::string string_value(std::string s) {
    if (s.size() < 2 || s.front() != '"' || s.back() != '"')
        throw std::invalid_argument("expected a model string");
    return s.substr(1, s.size() - 2);
}
std::string head(const Node& n) { return n.head.substr(n.head.rfind('`') + 1); }
std::string species(std::string s) {
    if (s.size() > 2 && s[s.size() - 2] == '.' && (s.back() == '+' || s.back() == '-'))
        s.resize(s.size() - 2);
    return s;
}
std::string integer_list(const ints& v) {
    strings text;
    for (int i : v)
        text.push_back(std::to_string(i));
    return "{" + join(text, ", ") + "}";
}
bool incoming(const spinas_project& p, std::size_t i) { return p.incoming[0] == i || p.incoming[1] == i; }

struct leg_info {
    bool massive;
    ints helicities;
};
int physical_helicity(const model_particle& p, const std::string& input, bool beam) {
    int all_in = 0;
    if (input != species(input))
        all_in = input.back() == '+' ? p.spin2 : -p.spin2;
    else if (p.spin2 == 1 && (p.auxiliary == "L" || p.auxiliary == "R"))
        all_in = (input == p.name ? 1 : -1) * (p.auxiliary == "L" ? -1 : 1);
    else if (p.spin2 && p.mass == "0")
        throw std::invalid_argument("a massless spin-carrying external state needs a definite helicity: " +
                                    input);
    return !beam && p.spin2 % 2 ? -all_in : all_in;
}
// Bound the separate search for repeated open spinor currents.
constexpr size_t open_current_minimum = 32768;
// Keep continuation lines short enough to follow a formula in an editor.
std::string readable_formula(const std::string& prefix, const std::string& expression) {
    std::istringstream input(expression);
    std::string result = prefix;
    std::size_t column = prefix.size();
    for (std::string word; input >> word;) {
        if (column + 1 + word.size() > 108) {
            result += "\n        " + word;
            column = 8 + word.size();
        } else {
            result += ' ' + word;
            column += 1 + word.size();
        }
    }
    return result + ';';
}

struct plan {
    spinas_project project;
    std::vector<leg_info> legs;
    const model& m;
    validation::parameters values;
    std::vector<std::complex<long double>> defaults;
    std::map<std::string, std::pair<std::string, std::complex<long double>>> known;
    std::set<std::string> widths;
    std::map<std::string, std::string> width_by_mass;
    std::set<std::string> ambiguous_widths;
    strings masses, point_lines, chain_lines, derived_updates;
    struct point_cache {
        std::map<std::string, size_t> entries;
        strings statements;
        std::string insert(const std::string& group, const std::string& expr, bool spin = false,
                           const std::string& spin_value = "ls") {
            auto [it, fresh] = entries.emplace(expr, entries.size());
            auto name = group + "[" + std::to_string(it->second) + "]";
            if (fresh) {
                if (spin) statements.push_back("    for (int ls : {-1, 1})");
                statements.push_back(std::string(spin ? "        " : "    ") + name + (spin ? "[(ls > 0)]" : "") + " = " + expr + ";");
            }
            return spin ? name + "[(" + spin_value + " > 0)]" : name;
        }
    };
    point_cache sums, insertions, massless_bras, massive_bras, partials;
    struct chain_word {
        std::string left, right;
        strings matrices;
        bool lm, rm, minus;
    };
    bool consider_chain_stream = false;
    std::vector<chain_word> chain_words;
    // In a large chain table the same SPINAS vector or matrix may be read
    // thousands of times. Keep its two or four complex entries once. Prefixes
    // retain the original multiplication order, including signed insertions.
    std::string chain_stream() const {
        if (chain_words.size() < 96 || chain_words.size() != chains.size()) return {};
        std::map<std::string, size_t> ends, matrices;
        std::map<std::pair<size_t, size_t>, size_t> prefixes;
        size_t count = 0;
        auto endpoint = [&](std::string call, bool massive, int spin) {
            if (massive) call.replace(call.find('(') + 1, 2, spin ? "1" : "-1");
            auto [it, fresh] = ends.emplace(call, count);
            if (fresh) ++count;
            return it->second;
        };
        std::ostringstream steps, dots;
        for (size_t i = 0; i < chain_words.size(); ++i) {
            const auto& c = chain_words[i];
            for (int ls = 0; ls <= c.lm; ++ls) {
                auto bra = endpoint(c.left, c.lm, ls);
                for (const auto& m : c.matrices) {
                    auto matrix = matrices.emplace(m, matrices.size()).first->second;
                    auto [it, fresh] = prefixes.try_emplace({bra,matrix}, count);
                    if (fresh)
                        steps << "            {" << count++ << "," << bra << "," << matrix << "},\n";
                    bra = it->second;
                }
                for (int rs = 0; rs <= c.rm; ++rs) {
                    auto ket = endpoint(c.right, c.rm, rs);
                    dots << "            {" << 4*i + 2*ls + rs << "," << bra << "," << ket
                         << "," << c.minus << "},\n";
                }
            }
        }
        if (2*count + 4*matrices.size() > spin_budget) return {};
        std::ostringstream out;
        out << "    {\n        // Cached SPINAS endpoints, matrix prefixes and final spinor products.\n"
               "        using Pair = std::array<cdouble,2>;\n"
               "        static thread_local Pair v[" << count << "];\n"
               "        const auto pair=[](const spinas::cvector& x){return Pair{x.get(0),x.get(1)};};\n";
        for (const auto& [call, slot] : ends)
            out << "        v[" << slot << "]=pair(" << call << ");\n";
        out << R"cpp(        const auto mul=[](const cdouble& x, const cdouble& y) {
            return cdouble{x.real()*y.real()-x.imag()*y.imag(),x.real()*y.imag()+x.imag()*y.real()};
        };
)cpp";
        if (!prefixes.empty()) {
            out << "        using Matrix = std::array<cdouble,4>;\n"
                   "        static thread_local Matrix m[" << matrices.size() << "];\n"
                   "        const auto matrix=[](const spinas::cmatrix& a){\n"
                   "            return Matrix{a.get(0,0),a.get(0,1),a.get(1,0),a.get(1,1)};};\n";
            for (const auto& [word, slot] : matrices)
                out << "        m[" << slot << "]=matrix(" << word << ");\n";
            out << "        static constexpr struct {unsigned dst,src,mat;} steps[] = {\n"
                << steps.str() << R"cpp(        };
        for (const auto& op : steps) {
            const auto& x=v[op.src];
            const auto& a=m[op.mat];
            v[op.dst]={mul(x[0],a[0])+mul(x[1],a[2]),mul(x[0],a[1])+mul(x[1],a[3])};
        }
)cpp";
        }
        out << "        static constexpr struct {unsigned dst,bra,ket,neg;} dots[] = {\n"
            << dots.str() << R"cpp(        };
        for (const auto& op : dots) {
            const auto& x=v[op.bra];
            const auto& y=v[op.ket];
            auto z=mul(x[0],y[0])+mul(x[1],y[1]);
            chains[op.dst/4][op.dst%4]=op.neg ? -z : z;
        }
    }
)cpp";
        return out.str();
    }
    int spinning_massive_legs = 0;
    ints binary_spin_legs;
    bool has_higher_spin = false;
    std::map<std::string,std::string> derived_slots;
    std::map<std::string, size_t> scalars, chains, coefficients;
    strings coefficient_lines;
    strings readable_parameters, readable_invariants, readable_components;
    strings readable_momentum_lines, readable_matrix_lines, readable_matrix_products;
    std::set<std::string> readable_names;
    struct spin_product {
        std::string name, constructor;
        bool left_massive, right_massive;
    };
    std::map<std::string, spin_product> readable_products;
    std::map<std::string, std::string> readable_momenta, readable_matrices;
    std::vector<std::string> functions;
    std::vector<std::string> dispatch, color_sums, color_amps;
    std::string color_tables, tensor_color_tables;
    std::map<size_t,size_t> color_functions;
    strings spin_declarations, spin_sums;
    bool has_polynomial_tables = false;
    bool optimized,stable_radiation;
    std::uint64_t expected_sums;
    unsigned spin_budget;
    bool colored = false, real_metric = false, color_workspace = false;
    std::string joint_body;
    double joint_ns = 0;
    std::vector<size_t> paired_weights, integration_paired;
    bool use_projections = false;
    std::vector<ints> exchangeable, final_groups;
    std::set<size_t> conditioned_components;
    plan(const model& model, const spinas_export_options& opt, const strings& names)
        : m(model), values(validation::model_parameters(m)),
          optimized(opt.code_style == spinas_code_style::optimized), stable_radiation(opt.stable_radiation),
          expected_sums(opt.expected_spin_sums),
          spin_budget(static_cast<unsigned>(std::min<std::size_t>(opt.max_spin_coefficients, 262144))) {
        auto& p = project;
        p.name = opt.name;
        p.incoming = opt.incoming;
        const auto n = names.size();
        if (n < 4 || p.incoming[0] >= n || p.incoming[1] >= n || p.incoming[0] == p.incoming[1])
            throw std::invalid_argument(
                "SPINAS expects two distinct incoming legs in a process with at least four legs");
        const auto& a = m.algebra();
        for (auto entries : {&m.variables(), &m.functions()})
            for (auto& par : *entries) {
                auto key = a.format(par.symbol);
                if (auto it = values.find(key); it != values.end())
                    known.emplace(par.name, std::make_pair(key, it->second));
            }
        // PropDen(q,m) identifies a species by its symbolic mass, never by
        // the current numerical value. A shared mass must have a unique width.
        for (const auto& particle : m.particles()) {
            if (particle.mass == "0") continue;
            auto name = particle.width;
            if (!name.empty() && name.front() == '!') name.erase(0, 1);
            if (name == "0" || !known.count(name)) name.clear();
            if (!name.empty()) {
                widths.insert(name);
                const auto value = known.at(name).second;
                if (particle.pdg && value.imag() == 0 && value.real() >= 0)
                    p.particle_width_defaults.emplace(std::to_string(std::abs(particle.pdg)), value.real());
            }
            auto par = std::find_if(known.begin(), known.end(),
                                    [&](const auto& item) { return item.second.first == particle.mass; });
            if (par == known.end()) continue;
            p.mass_parameter_pdgs.emplace(par->first, std::abs(particle.pdg));
            auto [it, inserted] = width_by_mass.emplace(par->first, name);
            if (!inserted && it->second != name)
                ambiguous_widths.insert(par->first);
        }
        std::map<int, int> outgoing_counts;
        for (size_t i = 0; i < n; ++i) {
            const auto& part = m.particle(names[i]);
            const int dimension = std::abs(part.color);
            if (dimension != 1 && dimension != 3 && dimension != 8)
                throw std::invalid_argument("unsupported external SU(3) representation");
            p.color_dimensions.push_back(dimension);
            colored |= dimension != 1;
            if (incoming(p, i))
                p.normalization /= dimension;
            bool beam = incoming(p, i), massive = part.mass != "0",
                 neutral = species(part.name) == species(part.antiname);
            int pdg = part.pdg * ((neutral || names[i] == part.name) ? 1 : -1);
            if (!beam && !neutral)
                pdg = -pdg;
            p.pdgs.push_back(pdg);
            p.physical_particles.push_back(species(beam ? names[i] : m.antiparticle(names[i])));
            p.spin2.push_back(part.spin2);
            ints helicities{0};
            if (!massive && part.spin2) {
                if (part.spin2 == 1 && (part.auxiliary == "L" || part.auxiliary == "R"))
                    helicities = {physical_helicity(part, names[i], beam)};
                else {
                    helicities.clear();
                    for (const auto& r : m.particles())
                        for (const auto& tag : {r.name, r.antiname})
                            if (species(tag) == species(names[i]) && tag != species(tag))
                                helicities.push_back(physical_helicity(r, tag, beam));
                    if (helicities.empty())
                        helicities = {-part.spin2, part.spin2};
                    std::sort(helicities.begin(), helicities.end());
                    helicities.erase(std::unique(helicities.begin(), helicities.end()), helicities.end());
                }
            }
            auto selected = opt.fixed_helicities.find(i);
            if (selected != opt.fixed_helicities.end()) {
                if (massive || !part.spin2 ||
                    std::find(helicities.begin(), helicities.end(), selected->second) == helicities.end())
                    throw std::invalid_argument("invalid fixed massless helicity selection");
                if (helicities.size() > 1)
                    p.complete_helicities = false;
                helicities = {selected->second};
            }
            legs.push_back({massive, helicities});
            if (massive && part.spin2) ++spinning_massive_legs;
            if (massive && part.spin2 == 1) binary_spin_legs.push_back(static_cast<int>(i));
            if (massive && part.spin2 > 1) has_higher_spin = true;
            if (beam)
                p.normalization /= massive ? part.spin2 + 1 : helicities.size();
            else
                p.symmetry_factor /= ++outgoing_counts[pdg];
            if (!massive) {
                masses.push_back("ldouble(0)");
                p.mass_defaults.push_back(0);
            } else {
                auto mass = values.find(part.mass);
                if (mass == values.end() || mass->second.imag() != 0 || mass->second.real() <= 0)
                    throw std::invalid_argument("unresolved massive external parameter: " + part.mass);
                auto par = std::find_if(known.begin(), known.end(),
                                        [&](const auto& x) { return x.second.first == part.mass; });
                if (par == known.end())
                    throw std::invalid_argument("unsupported external mass expression: " + part.mass);
                p.mass_parameter_pdgs.emplace(par->first, std::abs(pdg));
                p.mass_defaults.push_back(static_cast<double>(mass->second.real()));
                masses.push_back("hepcat_spinas::checked_mass(" + parameter(par->first) + ")");
            }
        }
        if (!opt.fixed_helicities.empty() && opt.fixed_helicities.rbegin()->first >= n)
            throw std::out_of_range("fixed helicity outside the process");
        p.normalization *= p.symmetry_factor;
        for (size_t i = 0; i < n; ++i) {
            if (legs[i].massive)
                continue;
            if (optimized && has_higher_spin && p.spin2[i] == 2 && spin_budget)
                consider_chain_stream = true;
            auto equivalent = [&](const ints& group) {
                auto j = static_cast<size_t>(group.front());
                return p.physical_particles[i] == p.physical_particles[j] && p.pdgs[i] == p.pdgs[j] && incoming(p, i) == incoming(p, j) &&
                       legs[i].helicities == legs[j].helicities;
            };
            auto add = [&](std::vector<ints>& groups) {
                auto it = std::find_if(groups.begin(), groups.end(), equivalent);
                if (it == groups.end()) groups.push_back({static_cast<int>(i)});
                else it->push_back(static_cast<int>(i));
            };
            if (p.spin2[i] % 2 == 0) add(exchangeable);
            // The identical-fermion sign cancels in a squared, color-summed
            // integrand. This does not make fermions Bose retry partners.
            if (!incoming(p, i) && legs[i].helicities.size() > 1) add(final_groups);
        }
        for (auto* groups : {&exchangeable, &final_groups})
            groups->erase(std::remove_if(groups->begin(), groups->end(),
                                        [](const auto& g) { return g.size() < 2; }), groups->end());
    }
    std::string particle(size_t i) const {
        return optimized ? "particles[" + std::to_string(i) + "]" : "p" + std::to_string(i + 1);
    }
    std::string readable_name(std::string name) {
        for (char& c : name)
            if (!std::isalnum(static_cast<unsigned char>(c)) || static_cast<unsigned char>(c) >= 128)
                c = '_';
        if (readable_names.insert(name).second) return name;
        for (size_t i = 2;; ++i) {
            auto alternate = name + "_" + std::to_string(i);
            if (readable_names.insert(alternate).second) return alternate;
        }
    }
    // Export independent model inputs. A dependent coupling or mass stays a
    // function of these inputs when SPINAS or the Monte Carlo changes them.
    std::string definition(Id id) {
        const auto& a = m.algebra();
        const auto& n = a.node(id);
        const auto name = head(n);
        mpq_class q;
        if (a.number(id, q))
            return "ldouble(" + literal(q.get_d()) + ")";
        if (name == "ModelParameter")
            return parameter(string_value(a.node(n.args.at(0)).head));
        if (name == "I")
            return "cdouble(0,1)";
        if (name == "Pi")
            return "std::acos(ldouble(-1))";
        strings args;
        for (Id child : n.args)
            args.push_back(definition(child));
        if (name == "Plus" || name == "Times")
            return "(" + join(args, name == "Times" ? " * " : " + ") + ")";
        static const std::map<std::string, std::string> calls{
            {"Sqrt", "sqrt"}, {"Power", "pow"}, {"Conjugate", "conj"}, {"Abs", "abs"},
            {"Re", "real"},   {"Im", "imag"},   {"Sin", "sin"},        {"Cos", "cos"},
            {"Tan", "tan"},   {"Exp", "exp"},   {"Log", "log"}};
        if (auto it = calls.find(name); it != calls.end())
            return "std::" + it->second + "(" + join(args, ", ") + ")";
        throw std::invalid_argument("unsupported SPINAS model relation " + a.format(id));
    }
    std::string parameter(const std::string& name) {
        const auto it = known.find(name);
        if (it == known.end())
            throw std::invalid_argument("SPINAS cannot resolve model parameter " + name);
        if (auto found=derived_slots.find(name); found!=derived_slots.end()) return found->second;
        for (const auto& f : m.functions()) if (f.name==name) {
            // Recursively materialize dependencies first, once per parameter update.
            auto rhs=definition(f.definition);
            auto slot = optimized ? "derived[" + std::to_string(derived_updates.size()) + "]"
                                  : readable_name("param_" + name);
            derived_updates.push_back("    "+slot+" = "+rhs+";");
            derived_slots.emplace(name,slot);
            return slot;
        }
        auto& p = project;
        auto index =
            std::find(p.parameter_names.begin(), p.parameter_names.end(), name) - p.parameter_names.begin();
        if (static_cast<size_t>(index) == p.parameter_names.size()) {
            p.parameter_names.push_back(name);
            if (!optimized) readable_parameters.push_back(readable_name("param_" + name));
            defaults.push_back(it->second.second);
            p.parameter_defaults.push_back(it->second.second.imag() == 0
                                               ? it->second.second.real()
                                               : std::numeric_limits<double>::quiet_NaN());
            if (widths.count(name))
                p.width_parameters.push_back(index);
        }
        return optimized ? "parameters[" + std::to_string(index) + "]" : readable_parameters[index];
    }
    std::string cache(const std::string& expr, std::string label = "invariant") {
        auto [it, inserted] = scalars.emplace(expr, scalars.size());
        if (inserted && !optimized) readable_invariants.push_back(readable_name(std::move(label)));
        const auto name = optimized ? "invariants[" + std::to_string(it->second) + "]"
                                    : readable_invariants[it->second];
        if (inserted)
            point_lines.push_back("    " + name + " = " + expr + ";");
        return name;
    }
    std::string named_momentum(const std::string& expression, const std::string& label) {
        auto it = readable_momenta.find(expression);
        if (it != readable_momenta.end()) return it->second;
        auto name = readable_name(label);
        readable_momenta.emplace(expression, name);
        readable_momentum_lines.push_back("    const auto " + name + " = " + expression + ";");
        return name;
    }
    std::string component_name(size_t i) const {
        return optimized ? "component_" + std::to_string(i) : readable_components[i];
    }
};
struct endpoint {
    int leg;
    bool angle, upper;
};
struct compiler {
    const Algebra& a;
    plan& p;
    const ints& perm;
    bool track = false;
    strings expressions;
    std::map<std::string, std::string> temporaries;
    bool point_scope = false;
    using spin_slot = std::pair<int, int>;
    static constexpr spin_slot independent{-1, 0}, several{-2, 0};
    spin_slot dependency = independent;
    const spinas_detail::current_catalog* currents = nullptr;
    void include(spin_slot other) {
        if (dependency == independent) dependency = other;
        else if (other != independent && dependency != other) dependency = several;
    }
    static std::string spin_index(spin_slot s) {
        return "indices[" + std::to_string(s.first) + "][" + std::to_string(s.second) + "]";
    }
    std::string spin_argument(endpoint e, ints& slots) {
        if (!p.legs[e.leg].massive) return {};
        int slot = slots[e.leg]++;
        if (slot >= p.project.spin2[e.leg])
            throw std::invalid_argument("too many massive spinor slots on leg " +
                                        std::to_string(e.leg + 1));
        include({e.leg, slot});
        if (p.optimized) return spin_index({e.leg, slot});
        return "ds" + std::to_string(e.leg + 1) +
               (p.project.spin2[e.leg] == 1 ? "" : std::string(1, char('a' + slot)));
    }
    // Massive slot occurrences along a product define an arbitrary ordering of
    // the symmetric spin tensor. Every summand starts with the same slot offsets.
    size_t mapped(Id id) const {
        int l = a.leg(id);
        if (l <= 0 || static_cast<size_t>(l) > perm.size())
            throw std::invalid_argument("invalid external momentum label: " + a.format(id));
        return perm[l - 1];
    }
    std::string temporary(const std::string& s) {
        // Brackets with only helicity endpoints and all kinematic coefficients
        // have one value for every massive spin assignment at this point.
        if (p.optimized && !point_scope && !track && dependency == independent) {
            auto [it, fresh] = p.coefficients.emplace(s, p.coefficients.size());
            auto name = "coefficients[" + std::to_string(it->second) + "]";
            if (fresh) p.coefficient_lines.push_back("    " + name + " = " + s + ";");
            return name;
        }
        // A contraction depending on one massive slot has just two values,
        // shared across the spin sum over all the other legs. Bound the cache
        // so a large generated process can still be used for polarized calls.
        constexpr size_t max_two_value_contractions = 4096;
        if (p.optimized && !point_scope && !track && dependency.first >= 0 && p.spinning_massive_legs >= 3 &&
            p.partials.entries.size() < max_two_value_contractions) {
            const auto index = spin_index(dependency);
            auto expr = s;
            for (size_t pos = 0; (pos = expr.find(index, pos)) != std::string::npos; pos += 2)
                expr.replace(pos, index.size(), "ls");
            return p.partials.insert("partials", expr, true, index);
        }
        if (point_scope)
            return p.cache(s);
        if (!p.optimized && s.size() <= 900)
            return "(" + s + ")";
        auto [it, added] = temporaries.emplace(s, (p.optimized ? "v" : "subexpression_") +
                                              std::to_string(temporaries.size()));
        if (added)
            expressions.push_back(s);
        return it->second;
    }
    endpoint end(Id id) const {
        auto& n = a.node(id);
        if (head(n) != "Spinor" || n.args.size() < 3)
            throw std::invalid_argument("unresolved spinor endpoint: " + a.format(id));
        auto kind = a.node(n.args.front()).head;
        if (kind != "\"Spin\"" && kind != "\"Helicity\"")
            throw std::invalid_argument("SPINAS needs physical external spinors: " + a.format(id));
        size_t type = 1;
        bool upper = true;
        if (a.node(n.args[type]).head == "\"Lower\"" || a.node(n.args[type]).head == "\"Upper\"")
            upper = a.node(n.args[type++]).head == "\"Upper\"";
        auto side = a.node(n.args.at(type)).head;
        if (side != "\"Angle\"" && side != "\"Square\"")
            throw std::invalid_argument("invalid spinor chirality");
        int leg = static_cast<int>(mapped(n.args.at(type + 1)));
        if ((kind == "\"Spin\"") != p.legs[leg].massive)
            throw std::invalid_argument("wrong spinor type for external mass");
        if (n.args.size() > type + 2) {
            mpq_class fixed;
            if (n.args.size() != type + 3 || a.number(n.args[type + 2], fixed))
                throw std::invalid_argument("fixed massive spin index in exported complete spin tensor");
        }
        return {leg, side == "\"Angle\"", upper};
    }
    void momentum(Id id, std::vector<mpq_class>& coefficients, mpq_class weight = 1) const {
        auto& n = a.node(id);
        auto h = head(n);
        if (h == "Mom" && n.args.size() == 1)
            return momentum(n.args[0], coefficients, weight);
        if (h == "Plus" || h == "Multiparticle") {
            for (auto arg : n.args)
                momentum(arg, coefficients, weight);
        } else if (h == "Times") {
            std::optional<Id> vector;
            for (Id arg : n.args) {
                mpq_class factor;
                if (a.number(arg, factor))
                    weight *= factor;
                else if (vector)
                    throw std::invalid_argument("nonlinear momentum: " + a.format(id));
                else
                    vector = arg;
            }
            if (!vector)
                throw std::invalid_argument("expected a momentum in " + a.format(id));
            momentum(*vector, coefficients, weight);
        } else {
            auto i = mapped(id);
            coefficients[i] += incoming(p.project, i) ? weight : -weight;
        }
    }
    // set_momenta checks conservation. A squared channel may use the
    // complementary subset, which avoids extra sums and subtractions
    // before subtracting the internal mass squared near a pole. Undo
    // crossing when testing for a subset. Never change signed insertions.
    void shorten_propagator(std::vector<mpq_class>& weights) const {
        std::size_t used = 0;
        int orientation = 0;
        for (std::size_t i = 0; i < weights.size(); ++i) {
            if (weights[i] == 0) continue;
            if (abs(weights[i]) != 1) return;
            const int sign = (weights[i] > 0) == incoming(p.project, i) ? 1 : -1;
            if (orientation && orientation != sign) return;
            orientation = sign;
            ++used;
        }
        const auto other = weights.size() - used;
        if (other < 2 || other >= used) return;
        for (std::size_t i = 0; i < weights.size(); ++i)
            weights[i] = weights[i] == 0 ? (incoming(p.project, i) ? 1 : -1) : 0;
    }
    std::string vector(const std::vector<Id>& labels, bool propagator = false) const {
        std::vector<mpq_class> weights(perm.size());
        for (Id l : labels)
            momentum(l, weights);
        if (propagator && p.optimized) shorten_propagator(weights);
        ints signed_labels;
        for (size_t i = 0; i < weights.size(); ++i) {
            auto w = weights[i];
            if (w.get_den() != 1 || abs(w) > 32) {
                strings components;
                for (int mu = 0; mu < 4; ++mu) {
                    strings terms;
                    for (size_t j = 0; j < weights.size(); ++j)
                        if (weights[j] != 0)
                            terms.push_back(rational(weights[j]) + " * momenta[" + std::to_string(j) + "][" +
                                            std::to_string(mu) + "]");
                    components.push_back(terms.empty() ? "0" : join(terms, " + "));
                }
                const auto expression = "hepcat_spinas::FourMomentum{" + join(components, ", ") + "}";
                return p.optimized ? p.sums.insert("sums", expression) : p.named_momentum(expression, "momentum");
            }
            for (long k = 0; k < std::abs(w.get_num().get_si()); ++k)
                signed_labels.push_back((w > 0 ? 1 : -1) * static_cast<int>(i + 1));
        }
        if (signed_labels.size() == 1 && signed_labels.front() > 0)
            return "momenta[" + std::to_string(signed_labels.front() - 1) + "]";
        const auto expression = "hepcat_spinas::sum_momenta(momenta, " + integer_list(signed_labels) + ")";
        if (p.optimized) return p.sums.insert("sums", expression);
        std::string label;
        for (int leg : signed_labels) {
            if (leg < 0) label += label.empty() ? "minus_" : "_minus_";
            else if (!label.empty()) label += "_plus_";
            label += p.particle(std::abs(leg) - 1);
        }
        return p.named_momentum(expression, label.empty() ? "zero_momentum" : label);
    }
    std::string insertion(Id momentum, bool upper) const {
        const auto label = vector({momentum});
        const auto matrix = "hepcat_spinas::momentum_matrix(" + label + (upper ? ", true)" : ", false)");
        if (p.optimized) return p.insertions.insert("insertions", matrix);
        auto it = p.readable_matrices.find(matrix);
        if (it != p.readable_matrices.end()) return it->second;
        const auto name = p.readable_name(std::string(upper ? "upper_" : "lower_") + label);
        p.readable_matrices.emplace(matrix, name);
        p.readable_matrix_lines.push_back("    const auto " + name + " = " + matrix + ";");
        return name;
    }
    static std::string rational(const mpq_class& q) {
        auto base = "ldouble(" + q.get_num().get_str() + ".0L)";
        return q.get_den() == 1 ? base : "(" + base + " / ldouble(" + q.get_den().get_str() + ".0L))";
    }
    std::string ep(endpoint s, bool left) const {
        auto fn = std::string(left ? "l" : "r") + (s.angle ? "angle" : "square");
        return p.particle(s.leg) + "." + fn + "(" +
               (p.legs[s.leg].massive
                    ? std::string(left ? "ls" : "rs") + ", " + (s.upper ? "true" : "false")
                    : "") +
               ")";
    }
    // Store both coordinates with the same crossing phase as the scalar
    // chain. The open object can then be dotted with any compatible endpoint.
    std::array<std::string, 2> coordinates(endpoint e, bool bra, const Node* chain, ints& slots) {
        auto word = ep(e, bra);
        if (chain) {
            const bool angle = end(chain->args.front()).angle;
            for (size_t k = 1; k + 1 < chain->args.size(); ++k) {
                const size_t j = bra ? k : chain->args.size() - 1 - k;
                auto matrix = insertion(chain->args[j], angle != (j % 2 != 0));
                word = bra ? "(" + word + " * " + matrix + ")" : "(" + matrix + " * " + word + ")";
            }
        }
        const bool minus = e.angle && !incoming(p.project, e.leg);
        const auto sign = minus ? "-" : "";
        const bool massive = p.legs[e.leg].massive;
        const std::string spin = bra ? "ls" : "rs";
        const auto [it, fresh] = p.chains.emplace("coordinates " + std::string(sign) + word, p.chains.size());
        const auto array = "chains[" + std::to_string(it->second) + "]";
        std::string index = "0";
        if (massive) {
            const spin_slot slot{e.leg, slots[e.leg]++};
            if (slot.second >= p.project.spin2[e.leg]) throw std::invalid_argument("too many current spin slots");
            include(slot);
            index = "(" + spin_index(slot) + " > 0)";
        }
        std::array<std::string, 2> out;
        for (size_t k = 0; k < out.size(); ++k) {
            const auto ktext = std::to_string(k);
            if (fresh) {
                if (massive) p.chain_lines.push_back("    for (int " + spin + " : {-1, 1})");
                p.chain_lines.push_back(std::string(massive ? "        " : "    ") + array + "[2 * " +
                    (massive ? "(" + spin + " > 0)" : "0") + " + " + ktext + "] = " + sign + word + ".get(" + ktext + ");");
            }
            out[k] = array + "[2 * " + index + " + " + ktext + "]";
        }
        return out;
    }
    std::string current(const spinas_detail::open_current& form, ints& slots) {
        const auto initial = slots;
        std::optional<ints> degree;
        std::array<strings, 2> terms;
        spin_slot total = independent;
        for (const auto& term : form.terms) {
            slots = initial;
            dependency = independent;
            strings weights;
            for (auto factor : term.weights) weights.push_back(emit(factor, slots));
            const auto& chain = a.node(term.chain);
            auto l = end(chain.args.front()), r = end(chain.args.back());
            if ((l.angle != r.angle) != ((chain.args.size()-2) % 2 != 0))
                throw std::invalid_argument("inconsistent open chain endpoint chiralities");
            auto open = coordinates(form.probe_on_left ? r : l, !form.probe_on_left, &chain, slots);
            for (size_t k = 0; k < open.size(); ++k) {
                weights.push_back(open[k]);
                terms[k].push_back(weights.size() == 1 ? open[k] : temporary(join(weights, " * ")));
                weights.pop_back();
            }
            if (degree && slots != *degree) throw std::invalid_argument("inconsistent current spin weights");
            degree = slots;
            include(total);
            total = dependency;
        }
        auto x = temporary(join(terms[0], " + "));
        auto y = temporary(join(terms[1], " + "));
        auto probe = coordinates(end(form.probe), form.probe_on_left, nullptr, slots);
        return temporary(x + " * " + probe[0] + " + " + y + " * " + probe[1]);
    }
    // SPINAS products take up to five individual momentum insertions.
    // A signed unit insertion only contributes an overall sign when crossed.
    std::optional<std::string> native_readable_chain(const Node& n, endpoint l, endpoint r,
                                                      bool minus, ints& slots) {
        if (n.args.size() > 7) return std::nullopt;
        strings labels{std::to_string(l.leg + 1)};
        strings args{l.angle ? "ANGLE" : "SQUARE", "&" + p.particle(l.leg)};
        if (!l.upper && p.legs[l.leg].massive) args.push_back("false");
        for (size_t j = 1; j + 1 < n.args.size(); ++j) {
            std::vector<mpq_class> weights(perm.size());
            momentum(n.args[j], weights);
            auto unit = std::find_if(weights.begin(), weights.end(), [](const auto& w) { return w != 0; });
            if (unit == weights.end() || abs(*unit) != 1 ||
                std::any_of(unit + 1, weights.end(), [](const auto& w) { return w != 0; }))
                return std::nullopt;
            minus ^= *unit < 0;
            const auto leg = static_cast<size_t>(unit - weights.begin());
            labels.push_back(std::to_string(leg + 1));
            args.push_back("&" + p.particle(leg));
        }
        labels.push_back(std::to_string(r.leg + 1));
        args.push_back("&" + p.particle(r.leg));
        if (!r.upper && p.legs[r.leg].massive) args.push_back("false");
        const auto constructor = "spinas::sproduct(" + join(args, ", ") + ")";
        auto it = p.readable_products.find(constructor);
        if (it == p.readable_products.end()) {
            auto name = std::string(l.angle ? "a" : "s") + join(labels, p.legs.size() < 10 ? "" : "_")
                        + (r.angle ? "a" : "s");
            if (!l.upper && p.legs[l.leg].massive) name += "_lower_left";
            if (!r.upper && p.legs[r.leg].massive) name += "_lower_right";
            it = p.readable_products.emplace(constructor,
                 plan::spin_product{p.readable_name(name), constructor, p.legs[l.leg].massive,
                                    p.legs[r.leg].massive}).first;
        }
        strings spins;
        for (auto endpoint : {l, r})
            if (auto spin = spin_argument(endpoint, slots); !spin.empty()) spins.push_back(spin);
        return (minus ? "-" : "") + it->second.name + ".v(" + join(spins, ", ") + ")";
    }
    std::string chain(const Node& n, ints& slots, std::string* table = nullptr) {
        if (n.args.size() < 2)
            throw std::invalid_argument("SPINAS chain requires two endpoints");
        endpoint l = end(n.args.front()), r = end(n.args.back());
        const bool odd = (n.args.size() - 2) % 2 != 0;
        if ((l.angle != r.angle) != odd)
            throw std::invalid_argument("inconsistent chain endpoint chiralities");
        const bool minus = (l.angle && !incoming(p.project, l.leg)) !=
                           (r.angle && !incoming(p.project, r.leg));
        if (!p.optimized)
            if (auto native = native_readable_chain(n, l, r, minus, slots)) return *native;
        auto bra = ep(l, true);
        strings matrices;
        for (size_t j = 1; j + 1 < n.args.size(); ++j) {
            auto matrix = insertion(n.args[j], l.angle != (j % 2 != 0));
            auto product = bra + " * " + matrix;
            if (p.consider_chain_stream) matrices.push_back(std::move(matrix));
            if (p.optimized)
                bra = p.legs[l.leg].massive ? p.massive_bras.insert("massive_bras", product, true)
                                            : p.massless_bras.insert("massless_bras", product);
            else
                bra = "(" + product + ")";
        }
        auto s = std::string(minus ? "-(" : "(") + bra + " * " + ep(r, false) + ")";
        auto [c, new_chain] = p.chains.emplace(s, p.chains.size());
        if (new_chain && !p.optimized)
            p.readable_matrix_products.push_back(p.readable_name(
                std::string(l.angle ? "angle_chain_" : "square_chain_") + std::to_string(l.leg + 1)
                + "_" + std::to_string(r.leg + 1)));
        const auto name = p.optimized ? "chains[" + std::to_string(c->second) + "]"
                                      : p.readable_matrix_products[c->second];
        auto index = [&](endpoint e) {
            auto spin = spin_argument(e, slots);
            return spin.empty() ? "0" : "(" + spin + " > 0)";
        };
        auto left = index(l), right = index(r);
        if (new_chain) {
            bool lm = p.legs[l.leg].massive, rm = p.legs[r.leg].massive;
            if (p.consider_chain_stream)
                p.chain_words.push_back({ep(l,true), ep(r,false), std::move(matrices), lm, rm, minus});
            auto statement = name + "[" + std::string(lm ? "2 * (ls > 0)" : "0") + " + " +
                             (rm ? "(rs > 0)" : "0") + "] = " + s + ";";
            std::string indent = "    ";
            if (lm) {
                p.chain_lines.push_back(indent + "for (int ls : {-1, 1})");
                indent += "    ";
            }
            if (rm) {
                p.chain_lines.push_back(indent + "for (int rs : {-1, 1})");
                indent += "    ";
            }
            p.chain_lines.push_back(indent + statement);
        }
        if (table) *table = name;
        return name + "[2 * " + left + " + " + right + "]";
    }
    std::string emit(Id id, ints& slots) {
        const auto h = head(a.node(id));
        const auto parent = dependency;
        dependency = independent;
        auto value = emit_raw(id, slots);
        include(parent);
        if (track && (h == "SpinorChain" || h == "ModelParameter" || h == "PropDen" || h == "MomProd" ||
                      h == "Mandelstahm" || h == "SpinorTrace" || h == "Mass" || p.known.count(h)))
            return "Scalar(" + value + ")";
        return value;
    }
    // For wide polynomials, store the factor order as data. A compiler otherwise
    // has to optimize thousands of unrolled complex products and a single
    // deeply nested addition. Carry the sum across blocks in its original order.
    std::string polynomial_sum(const Node& sum, ints& slots) {
        const auto initial = slots;
        std::optional<ints> degree;
        const std::string scalar = track ? "Scalar" : "cdouble";
        std::ostringstream code;
        code << "[&]() {\n        " << scalar << " total{};\n        bool first = true;\n";
        constexpr size_t block_size = 256;
        for (size_t begin = 0; begin < sum.args.size(); begin += block_size) {
            std::map<std::string, size_t> positions;
            strings operands;
            std::ostringstream terms;
            auto operand = [&](Id id) {
                const auto expression = emit(id, slots);
                auto [it, fresh] = positions.emplace(expression, operands.size());
                if (fresh) operands.push_back(expression);
                terms << it->second << ',';
            };
            const auto end = std::min(sum.args.size(), begin + block_size);
            for (size_t i = begin; i < end; ++i) {
                slots = initial;
                const auto id = sum.args[i];
                const auto& term = a.node(id);
                if (head(term) == "Times" && !term.args.empty()) {
                    terms << "\n                " << term.args.size() << ',';
                    for (Id factor : term.args) operand(factor);
                } else {
                    terms << "\n                1,";
                    operand(id);
                }
                if (degree && *degree != slots)
                    throw std::invalid_argument("inconsistent massive spin weights in sum");
                degree = slots;
            }
            code << "        {\n            const " << scalar << " operands[] = {\n                "
                 << join(operands, ",\n                ") << "\n            };\n"
                 << "            static constexpr unsigned terms[] = {" << terms.str() << "\n            };\n"
                 << "            accumulate_products(total, first, operands, terms);\n        }\n";
        }
        code << "        return total;\n    }()";
        p.has_polynomial_tables = true;
        return temporary(code.str());
    }
    std::string emit_raw(Id id, ints& slots) {
        mpq_class q;
        if (a.number(id, q))
            return rational(q);
        const auto& n = a.node(id);
        auto h = head(n);
        if (h == "SpinorChain") {
            if (point_scope)
                throw std::invalid_argument("propagator mass or width contains a spinor");
            return chain(n, slots);
        }
        if (h == "ModelParameter")
            return p.parameter(string_value(a.node(n.args.at(0)).head));
        if (h == "Complex" && n.args.size() == 2) {
            mpq_class re, im;
            if (!a.number(n.args[0], re) || !a.number(n.args[1], im))
                throw std::invalid_argument("expected an exact complex-number coefficient");
            return "cdouble(" + rational(re) + ", " + rational(im) + ")";
        }
        if (h == "Pi")
            return "ldouble(std::acos(ldouble(-1)))";
        if (h == "I")
            return "cdouble(0, 1)";
        if (h == "Mass" && n.args.size() == 1)
            return p.masses.at(mapped(n.args[0]));
        if (h == "MomProd" && n.args.size() == 2)
            return p.cache("hepcat_spinas::dot(" + vector({n.args[0]}) + ", " + vector({n.args[1]}) + ")");
        if (h == "Mandelstahm")
            return p.cache("hepcat_spinas::mass2(" + vector(n.args) + ")");
        if (h == "PropDen" && (n.args.size() == 2 || n.args.size() == 3)) {
            // Propagators are cached in set_momenta. Their mass and width can
            // themselves be arithmetic expressions of model parameters.
            compiler scalar{a, p, perm, false, {}, {}, true};
            auto mass = scalar.emit_raw(n.args[1], slots);
            std::string width;
            if (n.args.size() == 3) {
                // An explicit width (including zero) overrides the model.
                width = scalar.emit_raw(n.args[2], slots);
            } else if (head(a.node(n.args[1])) == "ModelParameter") {
                const auto& mass_node = a.node(n.args[1]);
                const auto name = string_value(a.node(mass_node.args.at(0)).head);
                if (p.ambiguous_widths.count(name))
                    throw std::invalid_argument("Ambiguous particle width for " + name +
                                                ". Specify the third argument of PropDen.");
                auto found = p.width_by_mass.find(name);
                if (found != p.width_by_mass.end() && !found->second.empty())
                    width = p.parameter(found->second);
            }
            const auto w = width.empty() ? "" : " + (widths_enabled ? cdouble(0, 1) * " + mass +
                                                   " * " + width + " : cdouble(0, 0))";
            if (p.stable_radiation) {
                // Avoid subtracting two nearly equal squared masses in
                // a soft propagator. A sign belongs to the crossing of
                // each momentum, independently of its electric charge.
                std::vector<mpq_class> weights(perm.size());
                momentum(n.args[0], weights);
                shorten_propagator(weights);
                std::vector<size_t> pair;
                for (size_t j=0;j<weights.size();++j)
                    if (weights[j]!=0) pair.push_back(j);
                if (pair.size()==2 && abs(weights[pair[0]])==1 && abs(weights[pair[1]])==1) {
                    if (p.legs[pair[1]].massive) std::swap(pair[0],pair[1]);
                    if (!p.legs[pair[1]].massive) {
                        const auto i=std::to_string(pair[0]),j=std::to_string(pair[1]);
                        const auto sign=weights[pair[0]]==weights[pair[1]]?" + ":" - ";
                        return p.cache("((external_masses["+i+"] - "+mass+") * (external_masses["+i+
                            "] + "+mass+")"+sign+"hepcat_spinas::radiation_invariant(momenta["+i+
                            "], momenta["+j+"], external_masses["+i+"]))"+w);
                    }
                }
            }
            const auto channel = vector({n.args[0]}, true);
            return p.cache("hepcat_spinas::mass2(" + channel + ") - " + mass + " * " + mass + w,
                           p.optimized ? "" : "pDen_" + channel);
        }
        if (h == "SpinorTrace") {
            if (n.args.size() % 2 != 0)
                throw std::invalid_argument("odd chiral spinor trace");
            if (n.args.empty())
                return "ldouble(2)";
            strings matrices;
            for (size_t i = 0; i < n.args.size(); ++i)
                matrices.push_back(insertion(n.args[i], i % 2 != 0));
            return p.cache("hepcat_spinas::matrix_trace(" + join(matrices, " * ") + ")");
        }
        if (h == "Plus" && currents) {
            const auto found = currents->find(id);
            if (found != currents->end()) return current(found->second, slots);
        }
        if (p.optimized && !point_scope && h == "Plus" && n.args.size() >= 512)
            return polynomial_sum(n, slots);
        if (h == "Times" || h == "Plus") {
            strings terms;
            strings denominators;
            auto initial = slots;
            std::optional<ints> sum_degree;
            for (auto arg : n.args) {
                if (h == "Plus")
                    slots = initial;
                const auto& factor = a.node(arg);
                if (!p.optimized && h == "Times" && head(factor) == "Power" &&
                    factor.args.size() == 2 && a.number(factor.args[1], q) && q == -1) {
                    const auto before = slots;
                    denominators.push_back(emit(factor.args[0], slots));
                    if (before != slots) throw std::invalid_argument("non-polynomial massive spin tensor");
                } else
                    terms.push_back(emit(arg, slots));
                if (h == "Plus" && sum_degree && *sum_degree != slots)
                    throw std::invalid_argument("inconsistent massive spin weights in sum");
                sum_degree = slots;
            }
            auto value = terms.empty() ? "ldouble(1)" : join(terms, h == "Times" ? " * " : " + ");
            for (const auto& denominator : denominators) value += " / (" + denominator + ")";
            return temporary(value);
        }
        if (h == "Power" && n.args.size() == 2) {
            auto before = slots;
            auto base = emit(n.args[0], slots);
            if (slots != before) {
                if (!a.number(n.args[1], q) || q.get_den() != 1 || q <= 0 || q > 64)
                    throw std::invalid_argument("non-polynomial massive spin tensor");
                strings factors{base};
                for (long j = 1; j < q.get_num().get_si(); ++j)
                    factors.push_back(emit(n.args[0], slots));
                return temporary(join(factors, " * "));
            }
            if (a.number(n.args[1], q) && q == -1)
                return temporary("ldouble(1) / (" + base + ")");
            if (a.number(n.args[1], q) && q == 2)
                return temporary(base + " * " + base);
            if (a.number(n.args[1], q) && q == mpq_class(1, 2))
                return temporary(std::string(track ? "hepcat_spinas::root(Scalar(" : "std::sqrt(cdouble(") +
                                 base + "))");
            return temporary(std::string(track ? "hepcat_spinas::power(Scalar(" : "std::pow(cdouble(") +
                             base + "), " + emit(n.args[1], slots) + ")");
        }
        const std::map<std::string, std::string> unary{
            {"Sqrt", "sqrt"}, {"Conjugate", "conj"}, {"Abs", "abs"}, {"Re", "real"}, {"Im", "imag"},
            {"Sin", "sin"},   {"Cos", "cos"},        {"Tan", "tan"}, {"Exp", "exp"}, {"Log", "log"}};
        if (auto it = unary.find(h); it != unary.end() && n.args.size() == 1)
            return temporary("std::" + it->second + "(cdouble(" + emit(n.args[0], slots) + "))");
        if (!n.compound && p.known.count(h))
            return p.parameter(h);
        throw std::invalid_argument("unsupported native SPINAS expression: " + a.format(id));
    }
};
bool condition_sensitive(const Algebra& a, Id id) {
    bool has_inverse_chain = false, supported = true;
    std::set<Id> visited;
    std::function<bool(Id)> contains_chain = [&](Id base) {
        const auto& n = a.node(base);
        return head(n) == "SpinorChain" || std::any_of(n.args.begin(), n.args.end(), contains_chain);
    };
    std::function<void(Id)> inspect = [&](Id term) {
        if (!visited.insert(term).second)
            return;
        const auto& n = a.node(term);
        auto h = head(n);
        if (h == "Power" && n.args.size() == 2) {
            mpq_class q;
            if (a.number(n.args[1], q) && q < 0 && contains_chain(n.args[0]))
                has_inverse_chain = true;
        }
        // Other analytic functions retain their original numeric evaluator.
        if (h == "Sqrt" || h == "Conjugate" || h == "Abs" || h == "Re" || h == "Im" || h == "Sin" ||
            h == "Cos" || h == "Tan" || h == "Exp" || h == "Log")
            supported = false;
        for (auto child : n.args)
            inspect(child);
    };
    inspect(id);
    return has_inverse_chain && supported;
}
// Each stage runs when its last required spin becomes known. Its shared
// storage contains only values used by a later stage of this same helicity.
bool emit_spin_schedule(plan& p, strings& rhs, const std::string& value,
                        const std::string& member, const ints& helicities, bool track,
                        spinas_spin_plan& choice) {
    const auto& legs = p.binary_spin_legs;
    if (p.colored || p.has_higher_spin || !p.spin_budget || !p.expected_sums ||
        legs.size() < 3 || legs.size() > 12 || rhs.empty()) return false;
    rhs.push_back(value);
    auto schedule = spinas_detail::schedule_spins(rhs, legs);
    const auto trial = spinas_detail::staged_plan(schedule, rhs, track, choice.scalar_ns);
    if (schedule.shared_count > p.spin_budget ||
        spinas_detail::total_cost(trial, p.expected_sums) >= spinas_detail::total_cost(choice, p.expected_sums)) {
        rhs.pop_back();
        return false;
    }
    choice = trial;
    const int width = spinas_detail::split_spin_stages(schedule, rhs, p.spin_budget);
    choice.workspace_coefficients = schedule.shared_count;
    p.project.has_fixed_helicity_spin_sum = true;
    const std::string type = track ? "Scalar" : "cdouble";
    const std::string prefix = track ? "template<class Scalar> " : "";
    const std::string signature = prefix + type + " ";
    const std::string sum_type = track ? "hepcat_spinas::conditioned_complex" : "cdouble";
    std::vector<strings> stages(legs.size() + 1);
    for (size_t i = 0; i < rhs.size(); ++i) {
        auto stage = schedule.stage[i];
        const int first = width ? schedule.local[i] / width * width : 0;
        auto expr = spinas_detail::scheduled_rhs(rhs[i], schedule, stage, first);
        if (i + 1 == rhs.size()) {
            stages[stage].push_back("    return " + expr + ";");
        } else {
            if (schedule.shared[i] >= 0)
                expr = "shared[" + std::to_string(schedule.shared[i]) + "] = " + expr;
            stages[stage].push_back("    const " + type + " v" + std::to_string(schedule.local[i]) +
                                    " = " + expr + ";");
        }
    }
    const auto& name = p.project.name;
    auto storage = [&](const std::string& scalar, bool summing) {
        return "spin_workspace<" + scalar + ", " + (summing ? "true" : "false") + ">(" +
               std::to_string(schedule.shared_count) + ")";
    };
    std::ostringstream polarized, sum;
    polarized << signature << name << "::" << member << "(const Indices& indices) const { // staged\n"
              << "    auto* shared = " << storage(type, false) << ";\n";
    sum << "ldouble " << name << "::" << member << "_sum() const {\n"
        << "    Indices indices{};\n    ldouble result=0;\n"
        << "    auto* shared = " << storage(sum_type, true) << ";\n";
    if (track) sum << "    Spins spins" << integer_list(helicities) << ";\n";
    std::string indent = "    ";
    strings functions;
    for (size_t i = 0; i < stages.size(); ++i) {
        if (i != 0) {
            auto leg = std::to_string(schedule.legs[i-1]);
            sum << indent << "for (int spin" << leg << " : {-1, 1}) {\n";
            indent += "    ";
            sum << indent << "indices[" << leg << "][0] = spin" << leg << ";\n";
            if (track) sum << indent << "spins[" << leg << "] = spin" << leg << ";\n";
        }
        if (stages[i].empty()) continue;
        const auto& lines = stages[i];
        const size_t step = width ? size_t(width) : lines.size();
        for (size_t first = 0; first < lines.size(); first += step) {
            const auto end = std::min(lines.size(), first + step);
            const auto stage = member + "_stage_" + std::to_string(i) +
                               (first ? "_part_" + std::to_string(first / step) : "");
            const auto args = "(const Indices& indices, " + type + "* shared) const";
            p.spin_declarations.push_back("    " + signature + stage + args + ";");
            const bool final = i == legs.size() && end == lines.size();
            std::ostringstream body;
            body << signature << name << "::" << stage << args << " {\n";
            for (size_t j = first; j < end; ++j) body << lines[j] << '\n';
            if (!final) body << "    return ldouble(0);\n";
            functions.push_back(body.str() + "}");
            auto call = [&](const std::string& scalar) {
                return stage + (track ? "<" + scalar + ">" : "") + "(indices, shared)";
            };
            polarized << "    " << (final ? "return " : "") << call(type) << ";\n";
            sum << indent << (final ? "const auto amplitude = " : "") << call(sum_type) << ";\n";
        }
    }
    if (track) {
        sum << indent << "if (hepcat_spinas::relative_condition(amplitude) > "
            << "1/std::sqrt(std::numeric_limits<ldouble>::epsilon())) result += amp_squared(spins);\n"
            << indent << "else result += std::norm(amplitude.value);\n";
    } else {
        // In a mixed family an exceptional untracked branch can still be
        // rescued by the ordinary conditioned helicity-permutation path.
        sum << indent << "if constexpr (checks_conditioning) {\n"
            << indent << "    if (!std::isfinite(std::abs(amplitude))) {\n"
            << indent << "        Spins spins" << integer_list(helicities) << ";\n";
        for (auto leg : legs)
            sum << indent << "        spins[" << leg << "] = indices[" << leg << "][0];\n";
        sum << indent << "        result += amp_squared(spins); continue;\n"
            << indent << "    }\n" << indent << "}\n"
            << indent << "result += std::norm(amplitude);\n";
    }
    for (size_t i = 0; i < legs.size(); ++i) {
        indent.resize(indent.size()-4);
        sum << indent << "}\n";
    }
    sum << "    return result;\n}";
    polarized << "}";
    functions.push_back(polarized.str());
    p.spin_declarations.push_back("    ldouble " + member + "_sum() const;");
    functions.push_back(sum.str());
    p.functions.push_back(join(functions, "\n\n"));
    return true;
}
// The kinematic coefficients are independent of the measured external colors.
// Evaluate them once per spin state, then combine them coherently for an
// individual assignment or sum its squared modulus with the SU(3) metric.
struct export_color_basis {
    std::vector<Id> amplitudes;
    validation_detail::projected_colors profiles;
    bool factored = false;
};

std::string color_weight(chart_detail::Parameters& numbers, Id id) {
    const auto weight = numbers.value(id);
    if (weight.c[1] || weight.c[3]) throw std::logic_error("unexpected irrational SU(3) weight");
    if (!weight.c[2]) return "ldouble(" + literal(weight.c[0].get_d()) + ")";
    return "cdouble(" + literal(weight.c[0].get_d()) + ", " + literal(weight.c[2].get_d()) + ")";
}

export_color_basis color_basis_for_export(Algebra& tree, Id root, const ints& dimensions, bool colored) {
    validation_detail::fundamental_color_projections project(tree, dimensions);
    if (colored && root != tree.integer(0)) {
        auto basis = decompose_color(tree, dimensions, {root});
        if (!basis.tensors.empty()) {
            export_color_basis out;
            out.profiles = project.components(basis.tensors);
            for (const auto& coefficient : basis.coefficients) out.amplitudes.push_back(coefficient.front());
            out.factored = true;
            return out;
        }
    }
    auto profiles = project.components({root});
    std::vector<Id> amplitudes;
    for (const auto& component : profiles.components) amplitudes.push_back(component.front());
    return {std::move(amplitudes), std::move(profiles), false};
}

// Many labeled helicities share exactly the same external color space.
// Normalize only the order of the three slots of f, retaining its sign.
// This bounds the tensor inventory by unoriented trees when the same
// internal color labels appear in opposite orders in other helicities.
Id orient_structures(Algebra& a, const std::vector<Id>& tensors, std::vector<Id> factors, int* phase=nullptr) {
    int sign = 1;
    for (auto t : tensors) {
        const auto& node = a.node(t);
        if (head(node) == "ColorStructure" && node.args.size() == 3) {
            auto slots = node.args;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = i + 1; j < 3; ++j)
                    if (slots[i] > slots[j]) {
                        std::swap(slots[i], slots[j]);
                        sign = -sign;
                    }
            t = a.call(node.head, slots);
        }
        factors.push_back(t);
    }
    if (phase) *phase=sign;
    else if (sign < 0) factors.push_back(a.integer(-1));
    return a.mul(std::move(factors));
}

// Do not allocate one entry per external color tuple. Each delta matching
// is a collection of open generator chains and closed traces. For a fixed
// assignment, each B matrix has at most one nonzero entry in each row and
// column, so following a line only requires a lookup per insertion.
using color_constant = validation_detail::color_number;
using color_gram = std::vector<std::vector<color_constant>>;

std::string color_literal(const color_constant& z) {
    if (z.imag()==0) return compiler::rational(z.real());
    return "cdouble(" + compiler::rational(z.real()) + ", " + compiler::rational(z.imag()) + ")";
}

std::optional<std::string> emit_color_lines(Algebra& a, const ints& reps, const std::vector<Id>& tensors,
                                           color_gram& gram, graph_detail::graph_data* graph=nullptr) {
    using namespace validation_detail;
    std::vector<color_flows> flows;
    color_polynomial split(a);
    for (Id id : tensors) {
        const auto terms=split.split(id);
        if (terms.size()!=1 || !terms.front().coefficients.empty()) return {};
        auto lines=color_network(a,reps,terms.front().tensors).flows(reps);
        if (!lines) return {};
        flows.push_back(std::move(*lines));
    }
    const size_t nf=std::count(reps.begin(),reps.end(),3), na=std::count(reps.begin(),reps.end(),8);
    const size_t n=tensors.size(), ends=nf+2*na;
    for (size_t i=0; i<n; ++i)
        for (size_t j=i; j<n; ++j) gram[i][j]=color_overlap(flows[i],flows[j],na);

    if (graph) {
        if (ends>=64) throw graph_detail::unsupported("Too many color endpoints");
        auto weight=[](const color_constant& z) {
            return graph_detail::number{std::stold(z.real().get_num().get_str()),std::stold(z.imag().get_num().get_str()),
                                        std::stold(z.real().get_den().get_str()),std::stold(z.imag().get_den().get_str())};
        };
        for (size_t i=0;i<n;++i)
            for (const auto& [pair,w]:flows[i])
                graph->lines.push_back({unsigned(i),weight(w),{pair.begin(),pair.end()}});
        for (const auto& matrix:color_basis::instance().b)
            for (bool flip:{false,true})
                for (unsigned i=0;i<3;++i) {
                    graph_detail::color_step step{};
                    for (unsigned j=0;j<3;++j) {
                        auto z=flip?matrix[j][i]:matrix[i][j];
                        if (z!=std::complex<int>{})
                            step={j,{static_cast<long double>(z.real()),static_cast<long double>(z.imag())}};
                    }
                    graph->steps.push_back(step);
                }
        return std::string{};
    }
    std::ostringstream out;
    out << "namespace {\n"
        << "struct color_line { unsigned basis; cdouble factor; unsigned pair[" << ends << "]; };\n"
        << "static const color_line lines[] = {\n";
    for (size_t i=0; i<n; ++i)
        for (const auto& [pair,w] : flows[i]) {
            bool single_trace=false;
            for (size_t j=nf; j<ends; j+=2)
                if (pair[j]==j+1) single_trace=true;
            if (single_trace) continue; // Tr(B)=0 for every fixed color
            out << "    {" << i << ", " << color_literal(w) << ", {";
            for (auto j : pair) out << j << ",";
            out << "}},\n";
        }
    out << "};\nstruct color_step { unsigned next; cdouble weight; };\n"
        << "static const color_step steps[8][2][3] = {\n";
    for (const auto& matrix : color_basis::instance().b) {
        out << "    {";
        for (int flip : {0,1}) {
            out << "{";
            for (int i=0; i<3; ++i) {
                int next=0;
                std::complex<int> weight{};
                for (int j=0; j<3; ++j) {
                    auto entry=flip ? matrix[j][i] : matrix[i][j];
                    if (entry==std::complex<int>{}) continue;
                    next=j;
                    weight=entry;
                }
                out << "{" << next << ", cdouble(" << weight.real() << "," << weight.imag() << ")},";
            }
            out << "},";
        }
        out << "},\n";
    }
    out << "};\nstatic cdouble fixed_color(unsigned long long assignment, const std::array<cdouble," << n << ">& b) {\n"
        << "    constexpr unsigned open = " << nf << ", ends = " << ends << ";\n"
        << "    unsigned colors[" << nf+na << "];\n";
    size_t fundamental=0, adjoint=nf;
    for (int dim : reps)
        if (dim>1) out << "    colors[" << (dim==3 ? fundamental++ : adjoint++) << "] = assignment % "
                       << dim << "; assignment /= " << dim << ";\n";
    out << R"(    cdouble result{};
    for (const auto& line : lines) {
        cdouble factor = line.factor;
        unsigned visited = 0;
        for (unsigned i = 0; i < ends; ++i) {
            if (visited & (1u << i)) continue;
            visited |= 1u << i;
            cdouble sum{};
            const bool trace = i >= open;
            for (unsigned start = 0; start < (trace ? 3u : 1u); ++start) {
                unsigned value = trace ? start : colors[i];
                unsigned j = trace ? i : line.pair[i];
                cdouble weight(1);
                while (j >= open) {
                    visited |= (1u << j) | (1u << (j ^ 1u));
                    const auto& step = steps[colors[open + (j-open)/2]][j%2][value];
                    value = step.next;
                    weight *= step.weight;
                    j = line.pair[j ^ 1u];
                    if (j == i) break;
                }
                visited |= 1u << j;
                if (value == (trace ? start : colors[j])) sum += weight;
            }
            factor *= sum;
            if (factor == cdouble{}) break;
        }
        result += factor * b[line.basis];
    }
    return result;
}
)";
    return out.str();
}

// For external colors c, the amplitude is w_c.b. Reduce the positive
// quadratic form sum_c metric_c |w_c.b|^2 over the Gaussian rationals.
// Completing each square keeps the numerical result a sum of norms.
std::string explicit_color_table(Algebra& a, const validation_detail::projected_colors& colors, color_gram& gram) {
    using number = validation_detail::color_number;
    const size_t n = colors.components.front().size();
    chart_detail::Parameters parameters(a, 0);
    std::map<Id,size_t> index;
    strings weights;
    std::ostringstream out;
    out << "namespace {\nstatic constexpr unsigned color_profiles[] = {";
    for (size_t i = 0; i < colors.assignment_component.size(); ++i) {
        if (i % 32 == 0) out << "\n    ";
        out << colors.assignment_component[i] << ',';
    }
    out << "\n};\nstatic constexpr unsigned color_entries[][" << n << "] = {\n";
    for (size_t r = 0; r < colors.components.size(); ++r) {
        out << "    {";
        std::vector<number> row;
        for (auto id : colors.components[r]) {
            auto [it, inserted] = index.emplace(id, weights.size());
            out << it->second << ',';
            const auto& c = parameters.value(id).c;
            if (c[1] || c[3]) throw std::logic_error("unexpected irrational SU(3) weight");
            row.emplace_back(c[0], c[2]);
            if (inserted) weights.push_back(color_literal(row.back()));
        }
        out << "},\n";
        for (size_t i = 0; i < n; ++i) {
            if (row[i] == number{}) continue;
            const auto weight = colors.summed_metric[r] * std::conj(row[i]);
            for (size_t j = i; j < n; ++j)
                if (row[j] != number{}) gram[i][j] += weight * row[j];
        }
    }
    out << "};\nstatic const cdouble color_weights[] = {" << join(weights, ", ") << "};\n"
        << "static cdouble fixed_color(unsigned assignment, const std::array<cdouble," << n << ">& b) {\n"
        << "    const auto& row = color_entries[color_profiles[assignment]];\n"
        << "    cdouble result{};\n"
        << "    for (unsigned j = 0; j < " << n << "; ++j) {\n"
        << "        const auto& w = color_weights[row[j]];\n"
        << "        if (w != cdouble{}) result += w * b[j];\n"
        << "    }\n    return result;\n}\n";
    return out.str();
}

std::string shared_color_code(Algebra& a, const ints& reps, const std::vector<Id>& tensors, bool& real_metric) {
    using number = validation_detail::color_number;
    const auto n=tensors.size();
    color_gram gram(n, std::vector<number>(n));
    std::ostringstream out;
    if (auto code=emit_color_lines(a,reps,tensors,gram))
        out << *code;
    else {
        validation_detail::fundamental_color_projections projection(a,reps);
        out << explicit_color_table(a,projection.components(tensors),gram);
    }
    real_metric = true;
    for (const auto& row : gram)
        for (const auto& w : row) real_metric &= (w.imag() == 0);
    out << "static inline ldouble summed_color(const std::array<cdouble," << n << ">& b) {\n"
        << "    ldouble result = 0;\n";
    for (size_t i = 0; i < n; ++i) {
        const auto pivot = gram[i][i].real();
        if (pivot <= 0 || gram[i][i].imag() != 0)
            throw std::logic_error("Expected a positive color metric in the independent basis");
        out << "    result += " << compiler::rational(pivot) << " * std::norm(b[" << i << "]";
        for (size_t j = i + 1; j < n; ++j) {
            if (gram[i][j] == number{}) continue;
            const number multiple = gram[i][j] / pivot;
            out << "\n        + " << color_literal(multiple) << " * b[" << j << "]";
            for (size_t k = j; k < n; ++k)
                gram[j][k] -= std::conj(multiple) * gram[i][k];
        }
        out << ");\n";
    }
    out << "    return result;\n}\n} // namespace\n";
    return out.str();
}

// Emit each shared product and sum once for this helicity, in dependency
// order. Only leaf values (spinor chains, propagators and scalar factors)
// use the ordinary compiler. A common node can have different spin slots.
void emit_color_program(plan& p, Algebra& tree, const ints& perm, int sign,
                        const std::vector<Id>& roots, const std::string& branch) {
    const auto number = p.functions.size();
    const auto name = p.component_name(number);
    const auto rank = roots.size();
    compiler gen{tree, p, perm, false, {}, {}};
    std::map<std::pair<Id,ints>,std::pair<int,ints>> seen;
    strings leaves;
    std::vector<int> program;
    int operations = 0;
    auto compile = [&](auto& self, Id id, ints& slots) -> int {
        const auto key = std::make_pair(id, slots);
        if (auto i = seen.find(key); i != seen.end()) {
            slots = i->second.second;
            return i->second.first;
        }
        const auto& node = tree.node(id);
        const bool sum = node.head == "Plus";
        int result;
        if (!node.args.empty() && (sum || node.head == "Times")) {
            std::vector<int> inputs;
            const auto before = slots;
            std::optional<ints> degree;
            for (auto operand : node.args) {
                if (sum) slots = before;
                inputs.push_back(self(self, operand, slots));
                if (sum && degree && slots != *degree)
                    throw std::invalid_argument("inconsistent massive spin weights in color program");
                degree = slots;
            }
            program.push_back((sum ? 1 : -1) * static_cast<int>(inputs.size()));
            program.insert(program.end(), inputs.begin(), inputs.end());
            result = operations++;
        } else {
            gen.dependency = compiler::independent;
            leaves.push_back(gen.emit(id, slots));
            result = -static_cast<int>(leaves.size());
        }
        seen.emplace(key, std::make_pair(result, slots));
        return result;
    };
    strings values;
    for (auto root : roots) {
        ints slots(perm.size());
        const int index = compile(compile, root, slots);
        for (size_t j = 0; j < perm.size(); ++j)
            if (root != tree.integer(0) && p.legs[j].massive && slots[j] != p.project.spin2[j])
                throw std::invalid_argument("invalid massive spin degree in color program");
        values.push_back(std::string(sign < 0 ? "-" : "") + "value(" + std::to_string(index) + ")");
    }
    std::ostringstream out;
    out << "std::array<cdouble," << rank << "> " << p.project.name << "::" << name
        << "(const Spins& spins) const {\n"
           "    if (!ready) throw std::logic_error(\"Call set_momenta before amp.\");\n"
           "    Indices indices{};\n";
    for (size_t j = 0; j < perm.size(); ++j)
        if (p.legs[j].massive && p.project.spin2[j] == 1)
            out << "    hepcat_spinas::check_spin(1, spins[" << j << "]);\n"
                << "    indices[" << j << "][0] = spins[" << j << "];\n";
    for (size_t j = 0; j < gen.expressions.size(); ++j)
        out << "    const cdouble v" << j << " = " << gen.expressions[j] << ";\n";
    const bool direct = spinas_detail::prefer_color_workspace(operations, leaves.size(),
                                                              p.spin_budget, p.expected_sums);
    if (direct) {
        // Use a contiguous scratch array. Each operand now needs a single
        // indexed load without decoding separate leaf and result offsets.
        p.color_workspace = true;
        out << "    auto* slots = color_workspace(" << (leaves.size() + operations) << ");\n";
        for (size_t i = 0; i < leaves.size(); ++i)
            out << "    slots[" << i << "] = " << leaves[i] << ";\n";
        for (size_t pc = 0; pc < program.size();) {
            int n = std::abs(program[pc++]);
            for (int j = 0; j < n; ++j) {
                auto& ref = program[pc++];
                ref = ref < 0 ? -1-ref : ref + int(leaves.size());
            }
        }
        out << "    const auto value=[&](int i){ return slots[i<0 ? -1-i : i+"
            << leaves.size() << "]; };\n";
    } else {
        out << "    const cdouble leaves[] = {\n        " << join(leaves,",\n        ") << "};\n"
        << "    std::vector<cdouble> results(" << operations << ");\n"
           "    const auto value = [&](int i){return i < 0 ? leaves[-1-i] : results[i];};\n";
    }
    if (operations) {
        out << "    static constexpr int program[] = {";
        for (size_t i = 0; i < program.size(); ++i) {
            if (i % 24 == 0) out << "\n        ";
            out << program[i] << ',';
        }
        out << "\n    };\n"
               "    const int* op = program;\n";
        if (direct)
            out << "    for(auto dst=slots+" << leaves.size() << ";dst!=slots+"
                << leaves.size()+operations << ";++dst){\n"
                   "        const int count=*op++;\n        auto z=slots[*op++];\n"
                   "        if (count>0) { for (int j=1;j<count;++j) z+=slots[*op++]; }\n"
                   "        else { for (int j=1;j< -count;++j) z*=slots[*op++]; }\n"
                   "        *dst=z;\n    }\n";
        else out << "    for (auto& result : results) {\n"
               "        const int count = *op++;\n"
               "        result = value(*op++);\n"
               "        if (count > 0) {\n"
               "            for (int j=1; j<count; ++j) result += value(*op++);\n"
               "        } else {\n"
               "            for (int j=1; j< -count; ++j) result *= value(*op++);\n"
               "        }\n"
               "    }\n";
    }
    out << "    return {" << join(values,", ") << "};\n}";
    p.color_functions.emplace(number, rank);
    p.functions.push_back(out.str());
    strings strides;
    size_t stride = 1;
    for (size_t i = 0; i < perm.size(); ++i) {
        if (p.project.color_dimensions[i] > 1)
            strides.push_back(std::to_string(stride) + "ULL * colors[" + std::to_string(perm[i]) + "]");
        stride *= p.project.color_dimensions[i];
    }
    p.color_amps.push_back("    " + branch + "return normalization * fixed_color(" +
                           join(strides, " + ") + ", " + name + "(spins));");
    p.color_sums.push_back("    " + branch + "return summed_color(" + name + "(spins));");
}


// Map the local scalar temporaries of each helicity into one dependency
// graph. A coefficient includes every spinor endpoint, momentum, parameter
// and error estimate it depends on. Identical text is shared only after
// local references have been translated to the common numbering.
struct joint_program {
    spinas_detail::spin_tensor_plan tensors;
    std::map<std::string, size_t> index;
    strings prelude;
    std::vector<unsigned> roots;
    std::vector<size_t> translation;
    explicit joint_program(unsigned budget) : tensors(budget, true) {}
    std::string translate(const std::string& rhs) const {
        std::string result;
        size_t position = 0;
        spinas_detail::spin_operands(rhs, [&](bool temp, unsigned i, size_t begin, size_t end) {
            if (!temp) throw std::logic_error("Spin dependence in tensor coefficient");
            result.append(rhs, position, begin-position);
            result += "v" + std::to_string(translation.at(i));
            position = end;
        });
        return result.append(rhs, position);
    }
    std::string map(const std::string& value, const strings& local) {
        while (translation.size() < local.size()) {
            auto rhs = translate(local[translation.size()]);
            auto [it, inserted] = index.emplace(rhs, prelude.size());
            if (inserted) prelude.push_back(std::move(rhs));
            translation.push_back(it->second);
        }
        return translate(value);
    }
};

// Build the entire massive spin sum from the same scalar and spinor-chain
// caches as the polarized evaluator. A cached node is independent of its
// position among the slots because each leg will be symmetrized.
std::string tensor_body(plan& p, Algebra& tree, const ints& perm, const export_color_basis& basis,
                        const std::string& metric, const ints& helicities, bool track, bool batch,
                        spinas_spin_plan& trial, joint_program* joint = nullptr,
                        size_t* node_count = nullptr) {
    if (!p.optimized || !p.spin_budget ||
        !p.expected_sums || !p.color_tables.empty() ||
        (!batch && trial.scalar_ns * p.expected_sums <= spinas_detail::tensor_compile_floor_ns))
        return {};
    ints rank(perm.size());
    unsigned total = 0;
    for (size_t i = 0; i < rank.size(); ++i) {
        if (p.legs[i].massive)
            rank[i] = p.project.spin2[i];
        if (rank[i] > 2)
            return {};
        total += rank[i];
    }
    // A rank-16 product has at most 2^16 spinor-column pairs.
    // The planner bounds live coefficients and constant tables separately.
    if (total < 2 || total > 16)
        return {};
    // This arena is shared by all helicities. Bound the expression being
    // compiled, not unrelated roots left in the same arena.
    if (tree.size() > 100000) {
        std::set<Id> seen;
        auto fits = [&](auto& self, Id id) -> bool {
            if (!seen.insert(id).second) return true;
            if (seen.size() > 100000) return false;
            for (auto child : tree.node(id).args)
                if (!self(self, child)) return false;
            return true;
        };
        for (auto id : basis.amplitudes)
            if (!fits(fits, id)) return {};
    }
    compiler gen{tree, p, perm, track, {}, {}};
    // A conservative component bound pays for large conditioned sums of
    // spin-one projections. Small sums retain the original norm estimate.
    const bool bound = track && batch && !joint && p.has_higher_spin &&
                       !basis.amplitudes.empty() && tree.cost(basis.amplitudes.front()) >= 16384;
    spinas_detail::spin_tensor_plan local(p.spin_budget, false, bound);
    auto& tensors = joint ? joint->tensors : local;
    if (joint) joint->translation.clear();
    std::map<Id, bool> depends;
    auto spinning = [&](auto& self, Id id) -> bool {
        if (auto it = depends.find(id); it != depends.end())
            return it->second;
        const auto& node = tree.node(id);
        if (head(node) == "SpinorChain")
            return depends[id] = rank[gen.end(node.args.front()).leg] || rank[gen.end(node.args.back()).leg];
        return depends[id] =
                   std::any_of(node.args.begin(), node.args.end(), [&](Id x) { return self(self, x); });
    };
    std::map<Id, unsigned> memo;
    bool supported = true;
    auto compile = [&](auto& self, Id id) -> unsigned {
        if (auto it = memo.find(id); it != memo.end())
            return it->second;
        const auto& node = tree.node(id);
        const auto h = head(node);
        if (spinning(spinning, id) && h != "SpinorChain") {
            std::vector<unsigned> args;
            if (h == "Plus") {
                std::vector<spinas_detail::spin_tensor_plan::product> terms;
                for (auto child : node.args) {
                    auto& factors = terms.emplace_back();
                    const auto& t = tree.node(child);
                    if (head(t) == "Times") {
                        for (auto x : t.args)
                            factors.push_back(self(self, x));
                    } else
                        factors.push_back(self(self, child));
                    if (!supported)
                        return 0;
                }
                return memo[id] = tensors.sum_products(std::move(terms));
            }
            if (h == "Times") {
                for (auto child : node.args) {
                    args.push_back(self(self, child));
                    if (!supported)
                        return 0;
                }
            } else if (h == "Power") {
                mpq_class power;
                if (!tree.number(node.args[1], power) || power != 2) {
                    supported = false;
                    return 0;
                }
                auto base = self(self, node.args[0]);
                if (!supported)
                    return 0;
                args = {base, base};
            } else {
                supported = false;
                return 0;
            }
            return memo[id] = tensors.combine(std::move(args), false);
        }
        ints degree(perm.size());
        gen.dependency = compiler::independent;
        if (h != "SpinorChain") {
            auto value = gen.emit(id, degree);
            if (joint) value = joint->map(value, gen.expressions);
            return memo[id] = tensors.leaf(std::move(degree), {std::move(value)});
        }
        // SPINAS stores each chain in the order 2*left+right. A massless
        // endpoint has index zero. Tensor slots run from the lowest leg up.
        std::string table;
        gen.chain(node, degree, &table);
        const int l = gen.end(node.args.front()).leg, r = gen.end(node.args.back()).leg;
        const bool lm = rank[l] != 0, rm = rank[r] != 0;
        strings entries(1 + lm + rm + (lm && rm && l != r));
        for (int i = 0; i <= lm; ++i)
            for (int j = 0; j <= rm; ++j) {
                const unsigned col = i * (1 + (rm && r < l)) + j * (1 + (lm && l < r));
                auto& entry = entries[col];
                if (!entry.empty())
                    entry += " + ";
                const auto value = table + "[" + std::to_string(2 * i + j) + "]";
                entry += bound ? "hepcat_spinas::projection_input(" + value + ")" :
                         track ? "Scalar(" + value + ")" : value;
            }
        return memo[id] = tensors.leaf(std::move(degree), std::move(entries));
    };
    std::vector<unsigned> roots;
    for (auto root : basis.amplitudes) {
        roots.push_back(compile(compile, root));
        if (!supported || (!track && !gen.expressions.empty()))
            return {};
    }
    if (node_count) *node_count = tensors.node_count() + gen.expressions.size();
    if (joint) {
        joint->roots.insert(joint->roots.end(), roots.begin(), roots.end());
        return {};
    }
    auto body = tensors.emit(roots, rank, metric, track ? integer_list(helicities) : "", batch);
    if (body.empty()) return {};
    trial = spinas_detail::tensor_plan(tensors.counts(), trial.scalar_ns, track, gen.expressions);
    if (!track) return body;
    // Propagate the same forward-error estimate as the polarized evaluator,
    // including purely kinematic subexpressions which may themselves cancel.
    std::ostringstream prelude;
    prelude << "    using Scalar = hepcat_spinas::conditioned_complex;\n";
    for (size_t i = 0; i < gen.expressions.size(); ++i)
        prelude << "    const Scalar v" << i << " = " << gen.expressions[i] << ";\n";
    return prelude.str() + body;
}

// A projection buffer lives until the next tensor call on this thread.
// Dispatch by physical massless helicities, including permuted mixed rows.
void emit_conditioned_sums(plan& p, const std::vector<std::pair<size_t, std::string>>& tensors) {
    const auto& type = p.project.name;
    const std::string pointer = "const hepcat_spinas::conditioned_complex* ";
    ints rank(p.legs.size());
    for (size_t i = 0; i < rank.size(); ++i)
        if (p.legs[i].massive) rank[i] = p.project.spin2[i];
    strings groups;
    for (const auto& group : p.exchangeable)
        groups.push_back(integer_list(group));
    std::ostringstream dispatcher;
    dispatcher << "\nldouble " << type << "::conditioned_sum(const Spins& fixed) const {\n"
               << spinas_detail::spin_tensor_plan::weights(rank)
               << "    static const auto orders = hepcat_spinas::bose_permutations<leg_count>({"
               << join(groups, ", ") << "});\n"
               << "    return hepcat_spinas::sum_projections(*this, momenta, fixed, weight, orders,\n"
               << "        [](const " << type << "& proc, const Spins& h) {\n";
    p.spin_declarations.push_back("    ldouble conditioned_sum(const Spins&) const;");
    for (size_t i = 0; i < tensors.size(); ++i) {
        const auto& [member, body] = tensors[i];
        const auto h = "Spins" + integer_list(p.project.helicities[i]);
        const auto name = "spin_projections_" + std::to_string(i);
        p.spin_declarations.push_back("    " + pointer + name + "() const;");
        p.functions[member] += "\n" + pointer + type + "::" + name + "() const {\n" + body + "}\n";
        dispatcher << "            if (h == " << h << ") return proc." << name << "();\n";
        p.spin_sums.push_back("    result += conditioned_sum(" + h + ");");
    }
    dispatcher << "            throw std::invalid_argument(\"Unavailable permuted helicity.\");\n"
                  "        });\n}\n";
    p.functions[tensors.front().first] += dispatcher.str();
}

std::string explicit_spin_loop(const plan& p, const ints& target) {
    std::ostringstream loop;
    loop << "    {\n        Spins spins" << integer_list(target) << ";\n";
    std::string indent = "        ";
    for (size_t i = 0; i < p.legs.size(); ++i) {
        if (!p.legs[i].massive || !p.project.spin2[i]) continue;
        const auto sub = "spins[" + std::to_string(i) + "]";
        const auto rank = p.project.spin2[i];
        loop << indent << "for (" << sub << " = " << -rank << "; " << sub
             << " <= " << rank << "; " << sub << " += 2)\n";
        indent += "    ";
    }
    loop << indent << "result += amp_squared(spins);\n    }";
    return loop.str();
}

struct tensor_source {
    const export_color_basis* basis;
    std::string metric;
    size_t nodes;
};

// The symmetric integration interface is explicit. The pointwise evaluator
// never identifies configurations just because outgoing momenta can be swapped.
std::vector<size_t> representative_weights(const plan& p, bool integrate, bool conjugate) {
    const auto& rows = p.project.helicities;
    std::vector<size_t> weights(rows.size());
    std::map<ints, size_t> first;
    auto key = [&](ints h) {
        if (integrate) {
            for (const auto& group : p.final_groups) {
                ints values;
                for (auto i : group) values.push_back(h[i]);
                std::sort(values.begin(), values.end());
                for (size_t i=0; i<group.size(); ++i) h[group[i]] = values[i];
            }
        }
        return h;
    };
    for (size_t i=0; i<rows.size(); ++i) {
        auto k = key(rows[i]);
        if (conjugate)
            k = std::min(k, key(rows[p.project.conjugate_partners[i]]));
        auto [pos, fresh] = first.emplace(std::move(k), i);
        ++weights[pos->second];
    }
    return weights;
}

void choose_joint_sum(plan& p, Algebra& tree, const ints& ranks,
                      const std::vector<spinas_detail::helicity_terms>& terms,
                      const std::vector<tensor_source>& sources, bool batch) {
    const auto& rows = p.project.helicities;
    if (!p.optimized || !p.expected_sums || !p.spin_budget || rows.size()<2) return;
    auto& partners = p.project.conjugate_partners;
    partners = spinas_detail::conjugate_partners(tree, rows, terms, ranks, p.project.incoming);
    p.paired_weights = representative_weights(p, false, true);
    p.project.integration_multiplicities = representative_weights(p, true, false);
    p.integration_paired = representative_weights(p, true, true);
    if (sources.size()!=rows.size() || (!batch && !p.conditioned_components.empty())) return;
    size_t count = 0, nodes = 0;
    double separate = 0;
    for (size_t i=0; i<rows.size(); ++i) {
        if (!p.paired_weights[i]) continue;
        const auto& plan = p.project.spin_plans[i];
        if (plan.method!="tensor" || sources[i].metric != sources.front().metric ||
            sources[i].basis->amplitudes.size()!=sources.front().basis->amplitudes.size()) return;
        nodes += sources[i].nodes;
        separate += plan.evaluation_ns;
        ++count;
    }
    if (count<2 || nodes>160000 ||
        separate*p.expected_sums < spinas_detail::tensor_compile_floor_ns) return;
    joint_program joint(p.spin_budget);
    const auto& metric = sources.front().metric;
    for (size_t i=0; i<rows.size(); ++i) {
        if (!p.paired_weights[i]) continue;
        auto trial = p.project.spin_plans[i];
        const auto& basis = *sources[i].basis;
        const auto earlier = joint.roots.size();
        tensor_body(p, tree, terms[i].permutation, basis, metric, rows[i], batch, batch, trial, &joint);
        if (joint.roots.size() != earlier + basis.amplitudes.size()) return;
        joint.tensors.row(basis.amplitudes.size(), p.paired_weights[i]);
    }
    const auto merged = joint.tensors.node_count()+joint.prelude.size();
    if (merged >= nodes) return;
    auto body = joint.tensors.emit(joint.roots, ranks, metric, batch ? "tracked" : "");
    if (body.empty()) return;
    const auto cost = spinas_detail::tensor_plan(joint.tensors.counts(), 0, batch, joint.prelude);
    if (!spinas_detail::prefer_joint(cost, separate, p.expected_sums)) return;
    std::ostringstream out;
    if (batch) out << "    using Scalar = hepcat_spinas::conditioned_complex;\n";
    for (size_t i=0; i<joint.prelude.size(); ++i)
        out << "    const Scalar v" << i << " = " << joint.prelude[i] << ";\n";
    p.joint_body = out.str()+body;
    p.joint_ns = cost.evaluation_ns;
    p.project.shared_spin_operations = nodes-merged;
    p.spin_declarations.push_back("    ldouble joint_spin_sum() const;");
}

#include "numerical_build.inc"

void compile_family(plan& p, const std::vector<spinas_component>& family, graph_builder* graph=nullptr) {
    const auto& names = family.front().particles;
    const size_t n = names.size();
    // Permute labels while the expression still has its analytic all-incoming
    // meaning. Crossing angles and momenta uses the target physical leg.
    struct source {
        Id expr;
        ints helicities;
    };
    Algebra tree;
    std::vector<source> sources;
    std::set<ints> provided;
    std::map<Id, export_color_basis> projected;
    const auto& dimensions = p.project.color_dimensions;
    // Share the color metric across helicities without changing the spin
    // evaluator. Keep the existing unrolled path for small color spaces.
    const double assignments = std::accumulate(dimensions.begin(), dimensions.end(), 1., std::multiplies<>{});
    const bool shared = p.colored && (graph || (p.optimized && assignments >= 4096));
    std::vector<Id> roots, normalized;
    for (auto& row : family) {
        if (row.expression.particle_count() != n || row.particles.size() != n)
            throw std::invalid_argument("helicity family has inconsistent external leg count");
        ints spins;
        for (size_t i = 0; i < n; ++i) {
            if (species(row.particles[i]) != species(names[i]))
                throw std::invalid_argument("inconsistent species/order in helicity family");
            auto& part = p.m.particle(row.particles[i]);
            spins.push_back(
                p.legs[i].massive ? 0 : physical_helicity(part, row.particles[i], incoming(p.project, i)));
        }
        if (!provided.insert(spins).second)
            throw std::invalid_argument("duplicate explicit helicity component");
        Id root = validation_detail::import_expression(tree, row.expression);
        if (graph && graph->automatic && !p.colored && !p.exchangeable.empty() &&
            condition_sensitive(tree,root))
            throw graph_detail::unsupported("Retain native cancellation checks for inverse spinor chains");
        sources.push_back({root, spins});
        if (!projected.count(root)) {
            validation_detail::color_polynomial colors(tree);
            std::vector<Id> oriented;
            std::map<Id,std::vector<Id>> color_groups;
            if (p.colored && root != tree.integer(0)) {
                // A stripped kinematic coefficient cannot be promoted to a full color amplitude.
                for (auto& term : colors.split(root)) {
                    std::set<int> external;
                    for (auto t : term.tensors)
                        for (auto idx : tree.node(t).args) {
                            const auto& n = tree.node(idx);
                            if (head(n) == "ColorIndex" && n.args.size() == 1)
                                external.insert(tree.leg(n.args[0]));
                        }
                    for (size_t i = 0; i < n; ++i)
                        if (p.project.color_dimensions[i] > 1 && !external.count(i + 1))
                            throw std::invalid_argument("incomplete external color tensor on leg " +
                                                        std::to_string(i + 1));
                    if (graph) {
                        // Collect each color tensor once. Repeatedly rebuilding a
                        // growing symbolic sum is quadratic in the number of terms.
                        int phase;
                        auto tensor=orient_structures(tree,term.tensors,{},&phase);
                        if (phase<0) term.coefficients.push_back(tree.integer(-1));
                        color_groups[tensor].push_back(tree.mul(std::move(term.coefficients)));
                    } else if (shared)
                        oriented.push_back(orient_structures(tree, term.tensors, std::move(term.coefficients)));
                }
            }
            for (auto& [tensor,coeffs]:color_groups)
                oriented.push_back(tree.mul({tensor,tree.add(std::move(coeffs))}));
            if (graph && (!p.colored || root==tree.integer(0))) {
                projected[root].amplitudes.push_back(root);
            } else if (oriented.empty()) {
                projected.emplace(root, color_basis_for_export(tree, root, dimensions, p.colored));
            } else {
                projected.try_emplace(root);
                roots.push_back(root);
                normalized.push_back(tree.add(std::move(oriented)));
            }
        }
    }
    if (!roots.empty()) {
        auto basis = decompose_color(tree, dimensions, normalized);
        if (graph && !basis.tensors.empty()) {
            graph->colors(tree,basis.tensors);
        } else if (!basis.tensors.empty()) {
            auto& tables = !p.has_higher_spin && assignments > 32768 ? p.color_tables : p.tensor_color_tables;
            tables = shared_color_code(tree, dimensions, basis.tensors, p.real_metric);
        }
        for (size_t i = 0; i < roots.size(); ++i) {
            auto& result = projected.at(roots[i]);
            if (basis.tensors.empty()) {
                result = color_basis_for_export(tree, roots[i], dimensions, p.colored);
                continue;
            }
            result.factored = true;
            for (const auto& coefficient : basis.coefficients) result.amplitudes.push_back(coefficient[i]);
        }
    }
    // Bose retries change only massless helicities. Every possible partner
    // must provide a conditioned tensor. Mixed families keep scalar retries.
    // Include spin-1/2 pairs in the joint retry. Higher-rank binary-only
    // products have a separate staged sum with its own fallback.
    const bool batch = !graph && p.optimized && (p.has_higher_spin || p.binary_spin_legs.size() == 2) &&
        !p.colored && !p.exchangeable.empty() &&
        std::all_of(projected.begin(), projected.end(), [&](const auto& row) {
            const auto& amps = row.second.amplitudes;
            return amps.size() == 1 && condition_sensitive(tree, amps.front());
        });
    ints ranks(n);
    for (size_t i = 0; i < n; ++i)
        if (p.legs[i].massive) ranks[i] = p.project.spin2[i];
    const spinas_detail::spin_work work(ranks);
    std::vector<std::pair<size_t, std::string>> tensor_sums;
    std::map<Id, spinas_detail::current_catalog> open_sums;
    std::vector<spinas_detail::helicity_terms> terms;
    std::vector<tensor_source> tensor_sources;
    std::function<void(ints&)> append = [&](ints& target) {
        if (target.size() < n) {
            for (int h : p.legs[target.size()].helicities) {
                target.push_back(h);
                append(target);
                target.pop_back();
            }
            return;
        }
        for (const auto& source : sources) {
            ints perm(n, -1);
            std::vector<bool> used(n);
            // Prefer the user's explicit representative, then Bose-related ones.
            if (provided.count(target) && target != source.helicities)
                continue;
            bool success = true;
            int sign = 1;
            for (size_t i = 0; i < n; ++i) {
                if (source.helicities[i] == target[i]) {
                    used[i] = true;
                    perm[i] = static_cast<int>(i);
                }
            }
            for (size_t i = 0; i < n && success; ++i)
                if (perm[i] < 0) {
                    auto compatible = [&](size_t j) {
                        if (used[j] || p.legs[i].massive || p.legs[j].massive ||
                            species(names[j]) != species(names[i]))
                            return false;
                        // Fermionic helicity reverses when the external role changes.
                        int h = source.helicities[i];
                        if (p.project.spin2[i] % 2 && incoming(p.project, i) != incoming(p.project, j))
                            h = -h;
                        return h == target[j];
                    };
                    size_t j = i;
                    for (j = 0; j < n && !compatible(j); ++j) {
                    }
                    if (j == n)
                        success = false;
                    else {
                        perm[i] = static_cast<int>(j);
                        used[j] = true;
                    }
                }
            if (!success)
                continue;
            for (size_t i = 0; i < n; ++i)
                if (p.project.spin2[i] % 2 && !p.legs[i].massive)
                    for (size_t j = i + 1; j < n; ++j)
                        if (species(names[i]) == species(names[j]) && perm[i] > perm[j])
                            sign = -sign;
            const auto& basis = projected.at(source.expr);
            if (graph) {
                graph->component(tree,basis.amplitudes,perm,sign,target);
                return;
            }
            const auto& colors = basis.profiles;
            // Only the same real, shared color metric permits a coefficient
            // conjugation proof. A color permutation is not that proof.
            bool certify = !p.colored || (p.real_metric && basis.factored);
            for (size_t i=0; i<n; ++i)
                if (dimensions[i]>1 && perm[i]!=int(i)) certify=false;
            terms.push_back({certify ? basis.amplitudes : std::vector<Id>{}, perm});
            strings conditions;
            for (size_t i = 0; i < n; ++i)
                if (!p.legs[i].massive && p.project.spin2[i])
                    conditions.push_back("spins[" + std::to_string(i) + "] == " + std::to_string(target[i]));
            const auto branch = conditions.empty() ? std::string{} : "if (" + join(conditions, " && ") + ") ";
            if (basis.factored && !p.color_tables.empty()) {
                emit_color_program(p, tree, perm, sign, basis.amplitudes, branch);
                p.project.spin_plans.push_back({"color"});
                p.project.helicities.push_back(target);
                if (std::all_of(basis.amplitudes.begin(),basis.amplitudes.end(),
                               [&](auto id){return id == tree.integer(0);}))
                    p.project.exact_zero_helicities.push_back(target);
                return;
            }
            std::string metric = "std::norm(basis0)";
            strings contributions, members;
            bool zero = true;
            auto& choice = p.project.spin_plans.emplace_back();
            std::string tensor;
            size_t node_count = 0;
            auto consider_tensor = [&](bool track) {
                if (tensor_sums.size() != p.project.helicities.size()) return;
                auto trial = choice;
                auto body = tensor_body(p, tree, perm, basis, metric, target, track, batch, trial, nullptr, &node_count);
                if (!body.empty() && (batch || spinas_detail::total_cost(trial, p.expected_sums) <
                                               spinas_detail::total_cost(choice, p.expected_sums))) {
                    choice = trial;
                    tensor = std::move(body);
                }
            };
            for (size_t ci = 0; ci < basis.amplitudes.size(); ++ci) {
                Id root = basis.amplitudes[ci];
                const bool component_zero = root == tree.integer(0);
                zero &= component_zero;
                const bool track = !p.colored && !p.exchangeable.empty() && condition_sensitive(tree, root);
                compiler gen{tree, p, perm, track, {}, {}};
                ints slots(n);
                // Discover before scalar lowering so unused closed contractions
                // never enter the phase-space-point cache. Related helicities
                // can use the same analytic current with different leg mappings.
                if (p.optimized && !track && !p.colored && !p.has_higher_spin && p.binary_spin_legs.size() >= 3 &&
                    tree.size() >= open_current_minimum) {
                    auto [it, fresh] = open_sums.try_emplace(root);
                    if (fresh)
                        it->second = spinas_detail::find_open_currents(tree, root, open_current_minimum);
                    if (!it->second.empty()) gen.currents = &it->second;
                }
                auto value = gen.emit(root, slots);
                for (size_t i = 0; i < n; ++i)
                    if (!component_zero && p.legs[i].massive && slots[i] != p.project.spin2[i])
                        throw std::invalid_argument("incomplete massive spin tensor on leg " +
                                                    std::to_string(i + 1));
                size_t number = p.functions.size();
                if (!p.optimized) {
                    std::string label = "amp";
                    for (size_t i = 0; i < target.size(); ++i)
                        if (!p.legs[i].massive && p.project.spin2[i]) label += target[i] > 0 ? "_plus" : "_minus";
                    if (label == "amp") label = "amp_spin";
                    if (p.colored) label += "_color" + std::to_string(ci);
                    p.readable_components.push_back(label);
                }
                const auto member = p.component_name(number);
                if (track)
                    p.conditioned_components.insert(number);
                const auto signed_value = (sign < 0 ? "-(" : "(") + value + ")";
                choice = spinas_detail::scalar_plan(choice.scalar_ns + work.scalar(gen.expressions, track));
                // For one colorless component we can compare both reuse
                // strategies before committing any staged function bodies.
                // A program with open currents has a different point cache.
                if (!p.colored && !gen.currents) consider_tensor(track);
                if (p.optimized && emit_spin_schedule(p, gen.expressions, signed_value, member, target, track, choice)) {
                    tensor.clear();
                    p.spin_sums.push_back("    result += " + member + "_sum();");
                } else {
                    strings body{std::string(track ? "template<class Scalar> Scalar " : "cdouble ") +
                                 p.project.name + "::" + member + "(const Indices& indices) const {"};
                    if (!p.optimized)
                        body.insert(body.begin(), "// Twice the external spin/helicity labels: " + integer_list(target));
                    const auto signed_expression = sign < 0 ? "-(" + value + ")" : value;
                    if (p.optimized) {
                        for (size_t j = 0; j < gen.expressions.size(); ++j)
                            body.push_back(std::string("    const ") + (track ? "Scalar" : "cdouble") + " v" +
                                           std::to_string(j) + " = " + gen.expressions[j] + ";");
                        body.push_back("    return " + signed_value + ";");
                    } else {
                        for (size_t i = 0; i < n && !component_zero; ++i) {
                            for (int slot = 0; slot < slots[i]; ++slot) {
                                const auto ds = "ds" + std::to_string(i + 1) +
                                    (p.project.spin2[i] == 1 ? "" : std::string(1, char('a' + slot)));
                                body.push_back("    const int " + ds + " = " +
                                               compiler::spin_index({static_cast<int>(i), slot}) + ";");
                            }
                        }
                        for (size_t j = 0; j < gen.expressions.size(); ++j)
                            body.push_back(readable_formula("    const auto subexpression_" +
                                           std::to_string(j) + " =", gen.expressions[j]));
                        body.push_back(readable_formula("    return", signed_expression));
                    }
                    body.push_back("}");
                    p.functions.push_back(join(body, "\n"));
                    if (!p.colored)
                        p.spin_sums.push_back(explicit_spin_loop(p, target));
                }
                members.push_back(member + (track ? "<Scalar>" : "") + "(indices)");
                if (p.colored && !basis.factored && !component_zero)
                    contributions.push_back(literal(colors.summed_metric[ci].get_d()) +
                                            " * std::norm(evaluate<cdouble>(spins, " + std::to_string(ci) +
                                            "))");
            }
            if (!p.colored)
                p.dispatch.push_back("    " + branch + "return " + members.front() + ";");
            else {
                strings choices;
                for (size_t ci = 0; ci < members.size(); ++ci)
                    choices.push_back("        case " + std::to_string(ci) + ": return " + members[ci] + ";");
                p.dispatch.push_back("    " + branch + "{\n      switch (color_component) {\n" +
                                     join(choices, "\n") + "\n      }\n    }");
                if (basis.factored && !p.tensor_color_tables.empty()) {
                    strings components, values, strides;
                    for (size_t i=0; i<members.size(); ++i) {
                        components.push_back("basis"+std::to_string(i));
                        values.push_back("evaluate<cdouble>(spins, "+std::to_string(i)+")");
                    }
                    size_t stride=1;
                    for (size_t i=0; i<n; ++i) {
                        if (dimensions[i]>1)
                            strides.push_back(std::to_string(stride)+"ULL * colors["+std::to_string(perm[i])+"]");
                        stride*=dimensions[i];
                    }
                    metric = "summed_color({"+join(components,", ")+"})";
                    p.color_sums.push_back("    "+branch+"return summed_color({"+join(values,", ")+"});");
                    p.color_amps.push_back("    "+branch+"return normalization * fixed_color("+
                                           join(strides," + ")+", {"+join(values,", ")+"});");
                } else {
                strings evaluated, combinations, color_choices;
                if (basis.factored) {
                    chart_detail::Parameters weights(tree, 0);
                    for (size_t i = 0; i < members.size(); ++i)
                        evaluated.push_back("        const auto basis" + std::to_string(i) +
                            " = evaluate<cdouble>(spins, " + std::to_string(i) + ");");
                    for (size_t row = 0; row < colors.components.size(); ++row) {
                        strings sum_terms, fixed_terms;
                        for (size_t i = 0; i < members.size(); ++i) {
                            const Id weight = colors.components[row][i];
                            if (weight == tree.integer(0) || basis.amplitudes[i] == tree.integer(0)) continue;
                            auto factor = weight == tree.integer(1) ? std::string{} : color_weight(weights, weight) + " * ";
                            sum_terms.push_back(factor + "basis" + std::to_string(i));
                            fixed_terms.push_back(factor + "evaluate<cdouble>(spins, " + std::to_string(i) + ")");
                        }
                        if (sum_terms.empty()) continue;
                        combinations.push_back(literal(colors.summed_metric[row].get_d()) +
                            " * std::norm(" + join(sum_terms, " + ") + ")");
                        color_choices.push_back("        case " + std::to_string(row) +
                            ": return normalization * (" + join(fixed_terms, " + ") + ");");
                    }
                    metric = combinations.empty() ? "0" : join(combinations, " + ");
                    p.color_sums.push_back("    " + branch + "{\n" + join(evaluated, "\n") +
                        "\n        return " + (combinations.empty() ? "0" : join(combinations, " +\n            ")) + ";\n    }");
                } else {
                    p.color_sums.push_back("    " + branch + "return " +
                        (contributions.empty() ? std::string("0") : join(contributions, " +\n        ")) + ";");
                }
                if (!basis.factored) {
                    strings terms;
                    for (size_t i = 0; i < members.size(); ++i)
                        terms.push_back(literal(colors.summed_metric[i].get_d()) +
                                        " * std::norm(basis" + std::to_string(i) + ")");
                    metric = terms.empty() ? "0" : join(terms, " + ");
                }
                if (zero)
                    p.color_amps.push_back("    " + branch + "return {};");
                else {
                    strings lookup, strides;
                    size_t stride = 1;
                    for (auto x : colors.assignment_component)
                        lookup.push_back(std::to_string(x));
                    for (size_t i = 0; i < n; ++i) {
                        if (p.project.color_dimensions[i] > 1)
                            strides.push_back(std::to_string(stride) + " * colors[" +
                                              std::to_string(perm[i]) + "]");
                        stride *= p.project.color_dimensions[i];
                    }
                    const auto index = "profile[" + join(strides, " + ") + "]";
                    const auto choose = basis.factored ?
                        "switch (" + index + ") {\n" + join(color_choices, "\n") + "\n        default: return {};\n        }" :
                        "return normalization * evaluate<cdouble>(spins, " + index + ");";
                    p.color_amps.push_back("    " + branch + "{\n        static constexpr unsigned profile[] = {" +
                        join(lookup, ",") + "};\n        " + choose + "\n    }");
                }
                }
            }
            // Colored amplitudes need all component costs and the full
            // interference metric before the tensor can be priced.
            if (p.colored) consider_tensor(false);
            tensor_sources.push_back({&basis, metric, node_count});
            if ((!tensor.empty() || !batch) && tensor_sums.size() == p.project.helicities.size())
                tensor_sums.emplace_back(p.functions.size() - 1, std::move(tensor));
            p.project.helicities.push_back(target);
            if (zero)
                p.project.exact_zero_helicities.push_back(target);
            return;
        }
        throw std::invalid_argument("incomplete SPINAS helicity coverage for " + integer_list(target));
    };
    ints t;
    append(t);
    if (graph) return graph->finish();
    // An ill-conditioned external spin projection may request another
    // helicity. Compare the entire family, including every retry partner.
    if (batch) {
        double scalar = 0, tensors = 0;
        for (const auto& row : p.project.spin_plans) {
            scalar += row.scalar_ns * p.expected_sums;
            tensors += spinas_detail::total_cost(row, p.expected_sums);
        }
        if (tensor_sums.size() != p.project.helicities.size() || tensors >= scalar) {
            tensor_sums.clear();
            for (auto& row : p.project.spin_plans) row = spinas_detail::scalar_plan(row.scalar_ns);
        }
    }
    choose_joint_sum(p, tree, ranks, terms, tensor_sources, batch && !tensor_sums.empty());
    // A difficult helicity need not disable reuse on the other rows.
    // A batch with Bose retries can change rows and still needs full coverage.
    if (tensor_sums.size() == p.project.helicities.size() &&
        std::any_of(tensor_sums.begin(), tensor_sums.end(), [](const auto& t) { return !t.second.empty(); })) {
        p.project.has_fixed_helicity_spin_sum = true;
        if (batch) {
            p.spin_sums.clear();
            p.use_projections = true;
            emit_conditioned_sums(p, tensor_sums);
            return;
        }
        p.spin_sums.resize(tensor_sums.size());
        for (size_t i = 0; i < tensor_sums.size(); ++i) {
            const auto name = "tensor_spin_sum_" + std::to_string(i);
            const auto& [member, body] = tensor_sums[i];
            if (body.empty()) {
                if (p.spin_sums[i].empty())
                    p.spin_sums[i] = explicit_spin_loop(p, p.project.helicities[i]);
                continue;
            }
            p.spin_sums[i] = "    result += " + name + "();";
            p.spin_declarations.push_back("    ldouble " + name + "() const;");
            p.functions[member] += "\nldouble " + p.project.name + "::" + name + "() const {\n" + body + "}\n";
        }
    }
}
std::string header(const plan& p) {
    auto& name = p.project.name;
    std::ostringstream out;
    int max_rank = 1;
    for (size_t i = 0; i < p.legs.size(); ++i)
        if (p.legs[i].massive)
            max_rank = std::max(max_rank, p.project.spin2[i]);
    out << "#pragma once\n#include \"spinas-runtime.hpp\"\n";
    if (!p.conditioned_components.empty())
        out << "#include \"spinas-conditioning.hpp\"\n";
    out << "\nnamespace hepcat_generated {\nclass " << name << " {\npublic:\n"
        << "    static constexpr std::size_t leg_count = " << p.legs.size()
        << ", parameter_count = " << p.defaults.size() << ";\n"
        << "    using Parameters = std::array<cdouble, parameter_count>;\n"
        << "    using Spins = std::array<int, leg_count>;\n    using Momenta = "
           "hepcat_spinas::Momenta<leg_count>;\n"
        << "    " << name << "();\n    explicit " << name << "(const Parameters& values);\n";
    if (!p.readable_products.empty())
        out << "    " << name << "(const " << name << "& other);\n"
            << "    " << name << "& operator=(const " << name << "& other);\n";
    out << "    static Parameters default_parameters();\n    static Spins default_spins();\n"
        << "    static constexpr std::array<std::size_t, 2> incoming_legs() { return {"
        << p.project.incoming[0] << ", " << p.project.incoming[1] << "}; }\n"
        << "    const Parameters& get_parameters() const { return parameters; }\n"
        << "    const std::array<ldouble, leg_count>& masses() const { return external_masses; }\n"
        << "    void set_parameters(const Parameters& values);\n"
        << "    void set_widths_enabled(bool enabled) { if (enabled != widths_enabled) { "
           "widths_enabled=enabled; ready=false; } }\n"
        << "    void set_momenta(const Momenta& physical);\n"
        << (p.colored ? "    using Colors = std::array<unsigned,leg_count>;\n    cdouble amp(const Spins& "
                        "spins,const Colors& colors) const;\n"
                      : "    cdouble amp(const Spins& spins) const;\n")
        << "    ldouble amp_squared(const Spins& spins) const;\n "
           "   ldouble spin_sum() const;\n";
    out << "    // Only for a symmetric observable integrated on full labeled phase space.\n"
        << "    ldouble integration_spin_sum() const;\n"
        << "    ldouble integration_amp2() const { return integration_spin_sum() * "
        << literal(p.project.normalization) << "; }\n";
    if (p.project.has_fixed_helicity_spin_sum)
        out << "    // Unaveraged spin and color sum at fixed massless helicities.\n"
               "    ldouble fixed_helicity_spin_sum(Spins fixed) const;\n";
    out << "    ldouble amp2() const { return spin_sum() * " << literal(p.project.normalization) << "; }\n"
        << "private:\n    using Indices = std::array<std::array<int, " << max_rank << ">, leg_count>;\n"
        << "    Parameters parameters;\n    std::array<ldouble, leg_count> external_masses{};\n"
        << "    Momenta momenta;\n    bool ready=false, widths_enabled=true;\n";
    if (p.optimized) {
        out << "    std::array<cdouble, " << p.derived_updates.size() << "> derived;\n"
            << "    std::array<spinas::particle, leg_count> particles;\n"
            << "    std::array<cdouble, " << p.scalars.size() << "> invariants;\n";
    } else {
        for (const auto& parameter : p.readable_parameters) out << "    cdouble " << parameter << ";\n";
        for (const auto& [parameter, member] : p.derived_slots) out << "    cdouble " << member << ";\n";
        for (size_t i = 0; i < p.legs.size(); ++i) out << "    spinas::particle " << p.particle(i) << ";\n";
        if (!p.readable_products.empty()) out << "    bool spin_products_bound = false;\n";
        for (const auto& entry : p.readable_products)
            out << "    mutable spinas::sproduct " << entry.second.name << ";\n";
        for (const auto& invariant : p.readable_invariants) out << "    cdouble " << invariant << ";\n";
    }
    if (p.optimized)
        out << "    std::array<std::array<cdouble, 4>, " << p.chains.size() << "> chains;\n";
    else
        for (const auto& chain : p.readable_matrix_products)
            out << "    std::array<cdouble, 4> " << chain << ";\n";
    out << "    template<class Scalar> Scalar evaluate(const Spins&,std::size_t color_component=0) const;\n"
        << "    template<class Scalar> Scalar component(const Spins&, const Indices&,std::size_t "
           "color_component) const;\n";
    if (!p.partials.entries.empty())
        out << "    std::array<std::array<cdouble, 2>, " << p.partials.entries.size() << "> partials;\n";
    if (!p.coefficients.empty())
        out << "    std::array<cdouble, " << p.coefficients.size() << "> coefficients;\n";
    if (p.project.has_fixed_helicity_spin_sum)
        out << "    template<class Scalar, bool Summing> static Scalar* spin_workspace(std::size_t);\n"
            << "    static constexpr bool checks_conditioning = "
            << (p.conditioned_components.empty() ? "false" : "true") << ";\n";
    if (std::find(p.paired_weights.begin(), p.paired_weights.end(), 0) != p.paired_weights.end()) {
        out << "    bool can_conjugate() const {\n"
               "        for (const auto& x : parameters) if (x.imag()!=0) return false;\n"
               "        for (const auto& x : derived) if (x.imag()!=0) return false;\n";
        if (std::any_of(p.point_lines.begin(), p.point_lines.end(), [](const auto& l) {
                return l.find("widths_enabled") != std::string::npos;
            })) out << "        if (widths_enabled) return false;\n";
        out << "        return true;\n    }\n";
    }
    if (p.color_workspace)
        out << "    static cdouble* color_workspace(std::size_t n) {\n"
               "        static thread_local std::vector<cdouble> work;\n"
               "        if (work.size()<n) work.resize(n);\n        return work.data();\n    }\n";
    for (const auto& decl : p.spin_declarations) out << decl << "\n";
    for (size_t i = 0; i < p.functions.size(); ++i) {
        if (auto c = p.color_functions.find(i); c != p.color_functions.end())
            out << "    std::array<cdouble," << c->second << "> " << p.component_name(i) << "(const Spins&) const;\n";
        else
            out << (p.conditioned_components.count(i) ? "    template<class Scalar> Scalar " : "    cdouble ")
                << p.component_name(i) << "(const Indices&) const;\n";
    }
    out << "};\n} // namespace hepcat_generated\n";
    return out.str();
}
// A large family can exhaust the compiler when every helicity is optimized
// in one translation unit. Keep each complete helicity (including its spin
// stages) together, and retain process.cpp as a standalone source.
std::vector<size_t> component_units(const strings& functions, size_t target_bytes) {
    if (functions.size() < 2 || target_bytes == 0) return {};
    size_t total = 0;
    for (const auto& body : functions) total += body.size();
    if (total <= target_bytes || total - target_bytes <= target_bytes) return {};
    std::vector<size_t> units;
    size_t unit = 1, bytes = 0;
    for (const auto& body : functions) {
        if (bytes && bytes + body.size() > target_bytes) {
            ++unit;
            bytes = 0;
        }
        units.push_back(unit);
        bytes += body.size();
    }
    return units;
}

// Every branch here uses the full amplitude, including all diagrams and
// color interference. Multiplicities apply to the squared result only.
bool reduced_rows(const std::vector<size_t>& weights) {
    return std::find(weights.begin(), weights.end(), 0) != weights.end();
}

void emit_weighted_rows(std::ostream& out, const plan& p, const std::vector<size_t>& weights) {
    out << "    {\n        ldouble sum = 0;\n";
    for (size_t i=0; i<weights.size(); ++i) {
        if (!weights[i]) continue;
        out << "        {\n            ldouble result=0;\n";
        if (p.project.has_fixed_helicity_spin_sum)
            out << p.spin_sums.at(i) << "\n";
        else out << explicit_spin_loop(p,p.project.helicities[i]) << "\n";
        out << "            sum += " << weights[i] << "*result;\n        }\n";
    }
    out << "        return sum;\n    }\n";
}

void emit_projection_sum(std::ostream& out, const plan& p, const std::vector<size_t>& weights) {
    ints rank(p.legs.size());
    for (size_t i=0;i<rank.size();++i)
        if (p.legs[i].massive) rank[i]=p.project.spin2[i];
    out << spinas_detail::spin_tensor_plan::weights(rank)
        << "    hepcat_spinas::projection_sum combined;\n"
           "    auto add_row=[&](const auto* a, unsigned count) {\n"
           "        for (std::size_t j=0;j<sizeof(weight)/sizeof(*weight);++j)\n"
           "            combined.add(a[j],weight[j]*count);\n    };\n";
    for (size_t i=0;i<weights.size();++i)
        if (weights[i]) out << "    add_row(spin_projections_" << i << "(),"
                                     << weights[i] << ");\n";
    out << "    if (combined.reliable()) return combined.value;\n";
}

// A smaller number of representatives need not beat a program that
// shares intermediate spinor products across all of its helicity rows.
bool prefer_representatives(const plan& p, const std::vector<size_t>& weights, bool paired) {
    if (!reduced_rows(weights)) return false;
    if (p.project.spin_plans.size() != weights.size()) return true;
    double separate = 0, grouped = 0;
    for (size_t i = 0; i < weights.size(); ++i) {
        const auto& row = p.project.spin_plans[i];
        const auto work = row.evaluation_ns > 0 ? row.evaluation_ns : row.scalar_ns;
        if (weights[i]) grouped += work;
        if (!paired || p.paired_weights[i]) separate += work;
    }
    // A complex parameter can disable both pairing and the joint program
    // built from paired rows. It cannot disable final-state interchange.
    if (p.joint_ns > 0 && (paired || !reduced_rows(p.paired_weights)))
        return grouped < 0.92 * p.joint_ns;
    return separate == 0 || grouped < 0.92 * separate;
}

void emit_integral_rows(std::ostream& out, const plan& p, const std::vector<size_t>& weights) {
    if (p.use_projections) {
        out << "    {\n";
        emit_projection_sum(out, p, weights);
        out << "    }\n";
    }
    emit_weighted_rows(out, p, weights);
}

void emit_family_sums(std::ostream& out, const plan& p) {
    const auto& name = p.project.name;
    const bool pair = reduced_rows(p.paired_weights);
    if (!p.joint_body.empty()) out << "ldouble " << name << "::joint_spin_sum() const {\n"
                                   << p.joint_body << "}\n\n";
    out << "ldouble " << name << "::integration_spin_sum() const {\n";
    const auto& weights = p.project.integration_multiplicities;
    const bool fold = prefer_representatives(p, weights, false);
    const bool fold_pair = pair && prefer_representatives(p, p.integration_paired, true);
    if (fold || fold_pair) {
        out << "    if (!ready) throw std::logic_error(\"Call set_momenta before integration.\");\n"
               "    Spins spins{};\n";
        if (pair && (weights != p.integration_paired || fold_pair != fold)) {
            out << "    if (can_conjugate()) {\n";
            if (fold_pair) emit_integral_rows(out, p, p.integration_paired);
            else out << "        return spin_sum();\n";
            out << "    }\n";
        }
        if (fold) emit_integral_rows(out, p, weights);
        else out << "    return spin_sum();\n";
    } else out << "    return spin_sum();\n";
    out << "}\n\nldouble " << name << "::spin_sum() const {\n"
           "    if (!ready) throw std::logic_error(\"Call set_momenta before spin_sum.\");\n"
           "    ldouble result=0;\n    Spins spins{};\n";
    if (pair) out << "    if (can_conjugate()) {\n";
    if (!p.joint_body.empty()) {
        out << "    const auto combined=joint_spin_sum();\n"
               "    if (combined >= 0 && std::isfinite(combined)) return combined;\n";
    } else if (p.use_projections && p.paired_weights.size()>1) {
        // A negligible row may remain badly conditioned after all its
        // permutations. Decide once for the complete unpolarized request.
        emit_projection_sum(out, p, p.paired_weights);
    }
    if (pair) {
        emit_weighted_rows(out, p, p.paired_weights);
        out << "    }\n";
    }
}

std::string source(const plan& p, const std::vector<size_t>& units) {
    const auto& project = p.project;
    auto& name = project.name;
    std::ostringstream out;
    out << "#include \"process.hpp\"\n\nnamespace hepcat_generated {\n";
    if (p.has_polynomial_tables)
        out << R"cpp(
template<class Scalar, std::size_t N>
static void accumulate_products(Scalar& total, bool& first, const Scalar* operands,
                                const unsigned (&terms)[N]) {
    for (std::size_t i = 0; i < N;) {
        const auto count = terms[i++];
        Scalar product = operands[terms[i++]];
        for (unsigned j = 1; j < count; ++j) product = product * operands[terms[i++]];
        if (first) {
            total = product;
            first = false;
        } else total = total + product;
    }
}
)cpp";
    if (p.project.has_fixed_helicity_spin_sum)
        out << "template<class Scalar, bool Summing> Scalar* " << name << "::spin_workspace(std::size_t count) {\n"
            << "    static thread_local std::vector<Scalar> values;\n"
            << "    if (values.size() < count) values.resize(count);\n    return values.data();\n}\n";
    const std::string core = units.empty() ? "" : "#if !defined(HEPCAT_PROCESS_UNIT) || HEPCAT_PROCESS_UNIT == 0\n";
    const std::string end = units.empty() ? "" : "#endif\n";
    out << p.tensor_color_tables << core << p.color_tables << name << "::" << name << "() : " << name << "(default_parameters()) {}\n"
        << name << "::" << name << "(const Parameters& values) { set_parameters(values); }\n\n";
    if (!p.readable_products.empty())
        out << "// Spinor products point to the particles owned by each process object.\n"
            << name << "::" << name << "(const " << name << "& other) { *this = other; }\n"
            << name << "& " << name << "::operator=(const " << name << "& other) {\n"
            << "    if (this != &other) {\n"
            << "        set_widths_enabled(other.widths_enabled);\n"
            << "        set_parameters(other.parameters);\n"
            << "        if (other.ready) set_momenta(other.momenta);\n"
            << "    }\n    return *this;\n}\n\n";
    out << name << "::Parameters " << name << "::default_parameters() {\n    return {\n";
    for (size_t i = 0; i < p.defaults.size(); ++i)
        out << "        cdouble(" << literal(p.defaults[i].real()) << ", " << literal(p.defaults[i].imag())
            << "), // " << project.parameter_names[i] << "\n";
    out << "    };\n}\n\n";
    ints defaults = project.helicities.front();
    for (size_t i = 0; i < p.legs.size(); ++i)
        if (p.legs[i].massive)
            defaults[i] = -project.spin2[i];
    out << name << "::Spins " << name << "::default_spins() { return " << integer_list(defaults) << "; }\n"
        << "void " << name << "::set_parameters(const Parameters& values) {\n    ready = false;\n"
        << "    for (auto v : values) if (!hepcat_spinas::finite_complex(v)) throw "
           "std::invalid_argument(\"Nonfinite parameter.\");\n"
        << "    parameters = values;\n";
    for (size_t i = 0; i < p.readable_parameters.size(); ++i)
        out << "    " << p.readable_parameters[i] << " = values[" << i << "];\n";
    if (!p.derived_updates.empty()) out << join(p.derived_updates, "\n") << '\n';
    out << "    external_masses = {" << join(p.masses, ", ") << "};\n";
    for (size_t i = 0; i < p.legs.size(); ++i)
        if (p.legs[i].massive && project.spin2[i] > 0)
            out << "    if (external_masses[" << i
                << "] == 0) throw std::invalid_argument(\"Re-export to change the massive spin "
                   "representation.\");\n";
    if (p.optimized)
        out << "    for (std::size_t i=0; i<leg_count; ++i) particles[i].set_mass(external_masses[i]);\n";
    else
        for (size_t i = 0; i < p.legs.size(); ++i)
            out << "    " << p.particle(i) << ".set_mass(external_masses[" << i << "]);\n";
    out << "}\n\n"
        << "void " << name << "::set_momenta(const Momenta& physical) {\n"
        << "    auto test = hepcat_spinas::validate_momenta(physical, external_masses, incoming_legs());\n"
        << "    if (!test.valid) throw std::invalid_argument(test.message);\n    ready = false;\n    momenta "
           "= physical;\n";
    if (p.optimized)
        out << "    for (std::size_t i=0; i<leg_count; ++i) particles[i].set_momentum(momenta[i].data());\n";
    else
        for (size_t i = 0; i < p.legs.size(); ++i)
            out << "    " << p.particle(i) << ".set_momentum(momenta[" << i << "].data());\n";
    if (!p.readable_products.empty()) {
        out << "\n    // Refresh the spinor products for this phase-space point.\n"
            << "    if (!spin_products_bound) {\n";
        for (const auto& entry : p.readable_products)
            out << "        " << entry.second.name << " = " << entry.second.constructor << ";\n";
        out << "        spin_products_bound = true;\n    } else {\n";
        for (const auto& entry : p.readable_products)
            out << "        " << entry.second.name << ".update();\n";
        out << "    }\n\n    // Fill each cache before the const amplitude calls.\n";
        for (const auto& [key, product] : p.readable_products) {
            const auto& name = product.name;
            if (product.left_massive && product.right_massive)
                out << "    for (int left : {-1, 1})\n"
                    << "        for (int right : {-1, 1}) (void)" << name << ".v(left, right);\n";
            else if (product.left_massive || product.right_massive)
                out << "    for (int spin : {-1, 1}) (void)" << name << ".v(spin);\n";
            else
                out << "    (void)" << name << ".v();\n";
        }
    }
    auto declare = [&](const auto& cache, const char* type, const char* name) {
        if (!cache.entries.empty())
            out << "    std::array<" << type << ", " << cache.entries.size() << "> " << name << ";\n";
    };
    declare(p.sums, "hepcat_spinas::FourMomentum", "sums");
    declare(p.insertions, "spinas::cmatrix", "insertions");
    auto stream = p.chain_stream();
    if (stream.empty()) {
        declare(p.massive_bras, "std::array<spinas::cvector, 2>", "massive_bras");
        declare(p.massless_bras, "spinas::cvector", "massless_bras");
    }
    if (!p.readable_momentum_lines.empty())
        out << "\n    // Propagator and compound insertion momenta.\n" << join(p.readable_momentum_lines, "\n") << '\n';
    if (!p.readable_matrix_lines.empty())
        out << "\n    // Chiral matrices for compound or long momentum chains.\n"
            << join(p.readable_matrix_lines, "\n") << '\n';
    out << join(p.sums.statements, "\n") << "\n" << join(p.insertions.statements, "\n") << "\n";
    if (stream.empty())
        out << join(p.massive_bras.statements, "\n") << "\n" << join(p.massless_bras.statements, "\n") << "\n";
    out << join(p.point_lines, "\n") << "\n"
        << (stream.empty() ? join(p.chain_lines, "\n") : stream) << "\n" << join(p.coefficient_lines, "\n") << "\n"
        << join(p.partials.statements, "\n") << "\n    ready = true;\n}\n\n"
        << end;
    for (size_t i = 0; i < p.functions.size(); ++i) {
        if (!units.empty() && (i == 0 || units[i - 1] != units[i]))
            out << "#if !defined(HEPCAT_PROCESS_UNIT) || HEPCAT_PROCESS_UNIT == " << units[i] << "\n";
        out << p.functions[i] << "\n\n";
        if (!units.empty() && p.conditioned_components.count(i)) {
            out << "#ifdef HEPCAT_PROCESS_UNIT\n";
            for (const auto* scalar : {"cdouble", "hepcat_spinas::conditioned_complex"})
                out << "template " << scalar << " " << name << "::" << p.component_name(i)
                    << "<" << scalar << ">(const Indices&) const;\n";
            out << "#endif\n";
        }
        if (!units.empty() && (i + 1 == units.size() || units[i + 1] != units[i]))
            out << end;
    }
    out << core << "template<class Scalar> Scalar " << name
        << "::component(const Spins& spins, const Indices& indices, std::size_t color_component) const {\n"
        << join(p.dispatch, "\n")
        << "\n    throw std::invalid_argument(\"Unavailable helicity in exported family.\");\n}\n\n"
        << "template<class Scalar> Scalar " << name
        << "::evaluate(const Spins& spins, std::size_t color_component) const {\n"
        << "    if (!ready) throw std::logic_error(\"Call set_momenta before amp.\");\n    Indices "
           "indices{};\n";
    std::string indent = "    ";
    strings vector_legs;
    for (size_t i = 0; i < p.legs.size(); ++i) {
        const auto s = "spins[" + std::to_string(i) + "]";
        int rank = project.spin2[i];
        if (!p.legs[i].massive && rank)
            continue;
        out << "    hepcat_spinas::check_spin(" << rank << ", " << s << ");\n";
        if (rank == 1)
            out << "    indices[" << i << "][0] = " << s << ";\n";
        if (rank > 1)
            vector_legs.push_back(std::to_string(i));
    }
    if (vector_legs.empty())
        out << "    return component<Scalar>(spins, indices, color_component);\n";
    else {
        out << "    Scalar result{};\n    ldouble normalization=1;\n";
        for (auto& leg : vector_legs) {
            auto rank = project.spin2[std::stoul(leg)];
            out << "    auto choices" << leg << " = hepcat_spinas::spinor_assignments(" << rank << ", spins["
                << leg << "]);\n";
            out << "    normalization *= hepcat_spinas::spinor_normalization(" << rank << ", spins[" << leg
                << "]);\n";
        }
        for (auto& leg : vector_legs) {
            out << indent << "for (const auto& choice : choices" << leg << ") {\n";
            indent += "    ";
            out << indent << "std::copy(choice.begin(), choice.end(), indices[" << leg << "].begin());\n";
        }
        out << indent << "result += component<Scalar>(spins, indices, color_component);\n";
        for (auto& leg : vector_legs) {
            indent.resize(indent.size() - 4);
            out << indent << "}\n";
        }
        out << "    return normalization * result;\n";
    }
    out << "}\n\n";
    if (p.colored) {
        out << "cdouble " << name << "::amp(const Spins& spins, const Colors& colors) const {\n";
        out << "    ldouble normalization=1;\n";
        for (size_t i = 0; i < project.color_dimensions.size(); ++i) {
            const auto dim = project.color_dimensions[i];
            out << "    if (colors[" << i << "] >= " << dim
                << ") throw std::out_of_range(\"External color index.\");\n";
            if (dim == 8)
                out << "    normalization /= (colors[" << i
                    << "] == 7 ? std::sqrt(ldouble(12)) : ldouble(2));\n";
        }
        out << join(p.color_amps, "\n")
            << "\n    throw std::invalid_argument(\"Unavailable helicity.\");\n}\n";
    } else
        out << "cdouble " << name << "::amp(const Spins& spins) const { return evaluate<cdouble>(spins); }\n";
    out << "\nldouble " << name << "::amp_squared(const Spins& spins) const {\n";
    if (p.colored)
        out << join(p.color_sums, "\n") << "\n    throw std::invalid_argument(\"Unavailable helicity.\");\n";
    else if (p.conditioned_components.empty())
        out << "    return std::norm(amp(spins));\n";
    else {
        strings groups;
        for (const auto& group : p.exchangeable)
            groups.push_back(integer_list(group));
        out << "    using tracked = hepcat_spinas::conditioned_complex;\n"
            << "    auto best = evaluate<tracked>(spins);\n"
            << "    auto condition = hepcat_spinas::relative_condition(best);\n"
            << "    const auto threshold = 1/std::sqrt(std::numeric_limits<ldouble>::epsilon());\n"
            << "    if (condition > threshold) {\n"
            << "        static const auto permutations = hepcat_spinas::bose_permutations<leg_count>({"
            << join(groups, ", ") << "});\n"
            << "        auto other = *this;\n"
            << "        for (std::size_t k=1; k<permutations.size(); ++k) {\n"
            << "            Momenta momenta_permuted; Spins spins_permuted;\n"
            << "            for (std::size_t leg=0; leg<leg_count; ++leg) {\n"
            << "                auto source=permutations[k][leg];\n"
            << "                momenta_permuted[leg]=momenta[source]; spins_permuted[leg]=spins[source];\n"
            << "            }\n"
            << "            other.set_momenta(momenta_permuted);\n"
            << "            auto trial=other.evaluate<tracked>(spins_permuted);\n"
            << "            auto error=hepcat_spinas::relative_condition(trial);\n"
            << "            if (error < condition) { best=trial; condition=error; }\n"
            << "            if (condition <= threshold) break;\n"
            << "        }\n    }\n    return std::norm(best.value);\n";
    }
    out << "}\n\n";
    emit_family_sums(out,p);
    if (p.project.has_fixed_helicity_spin_sum) {
        // Both schedules and their explicit fallback blocks are emitted in
        // physical helicity order. Reuse the same row without evaluating the
        // other helicities or dividing by an initial spin or color count.
        if (p.spin_sums.size() != project.helicities.size())
            throw std::logic_error("Inconsistent spin sum and helicity counts");
        out << join(p.spin_sums, "\n") << "\n    return result;\n}\n\n"
            << "ldouble " << name << "::fixed_helicity_spin_sum(Spins fixed) const {\n"
            << "    if (!ready) throw std::logic_error(\"Call set_momenta before fixed_helicity_spin_sum.\");\n"
            << "    ldouble result=0;\n";
        for (size_t i = 0; i < p.legs.size(); ++i)
            if (p.legs[i].massive || !project.spin2[i])
                out << "    fixed[" << i << "] = 0;\n";
        for (size_t i = 0; i < project.helicities.size(); ++i)
            out << "    if (fixed == Spins" << integer_list(project.helicities[i]) << ") {\n"
                << p.spin_sums[i] << "\n        return result;\n    }\n";
        out << "    throw std::invalid_argument(\"Unavailable helicity.\");\n}\n"
            << end << "} // namespace hepcat_generated\n";
        return out.str();
    }
    for (size_t i = 0; i < p.legs.size(); ++i) {
        ints allowed = p.legs[i].helicities;
        if (p.legs[i].massive) {
            allowed.clear();
            for (int j = -project.spin2[i]; j <= project.spin2[i]; j += 2)
                allowed.push_back(j);
        }
        out << indent << "for (int h" << i << " : " << integer_list(allowed) << ") {\n";
        indent += "    ";
        out << indent << "spins[" << i << "] = h" << i << ";\n";
    }
    out << indent << "result += amp_squared(spins);\n";
    for (size_t i = 0; i < p.legs.size(); ++i) {
        indent.resize(indent.size() - 4);
        out << indent << "}\n";
    }
    out << "    return result;\n}\n" << end << "} // namespace hepcat_generated\n";
    return out.str();
}
std::string cmake_path(const fs::path& path) {
    auto text = path.generic_string();
    std::string delim = "=";
    while (text.find("]" + delim + "]") != std::string::npos)
        delim += "=";
    return "[" + delim + "[" + text + "]" + delim + "]";
}
std::string cmake(const std::string& name, const fs::path& spinas, size_t last_unit) {
    std::string sources = "process.cpp", setup;
    if (last_unit) {
        setup = "set(process_sources)\nforeach(unit RANGE 0 " + std::to_string(last_unit) + ")\n"
                "  set(wrapper \"${CMAKE_CURRENT_BINARY_DIR}/process_unit_${unit}.cpp\")\n"
                "  file(GENERATE OUTPUT \"${wrapper}\" CONTENT \"#define HEPCAT_PROCESS_UNIT ${unit}\\n#include \\\"process.cpp\\\"\\n\")\n"
                "  list(APPEND process_sources \"${wrapper}\")\nendforeach()\n";
        sources = "${process_sources}";
    }
    return "cmake_minimum_required(VERSION 3.18)\nproject(" + name +
           " LANGUAGES CXX)\n"
           "if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)\n  set(CMAKE_BUILD_TYPE Release CACHE "
           "STRING \"Build type\" FORCE)\nendif()\n"
           "set(SPINAS_ROOT " +
           cmake_path(spinas) +
           " CACHE PATH \"Path to SPINAS\")\n"
           "find_path(SPINAS_INCLUDE_DIR spinas.h HINTS \"${SPINAS_ROOT}/include\" REQUIRED)\n"
           "find_library(SPINAS_LIBRARY NAMES spinas spinas_shared HINTS \"${SPINAS_ROOT}/build\" "
           "\"${SPINAS_ROOT}/lib\" REQUIRED)\n"
           "set(SPINAS_PRECISION AUTO CACHE STRING \"SPINAS ABI: AUTO, DOUBLE or LONG_DOUBLE\")\n"
           "if(SPINAS_PRECISION STREQUAL AUTO)\n"
           "  if(EXISTS \"${SPINAS_ROOT}/build/CMakeCache.txt\")\n"
           "    file(STRINGS \"${SPINAS_ROOT}/build/CMakeCache.txt\" abi REGEX "
           "\"^PRECISION_TYPE:STRING=(LONG_DOUBLE|DOUBLE)$\")\n"
           "    string(REGEX REPLACE \"^PRECISION_TYPE:STRING=\" \"\" SPINAS_PRECISION \"${abi}\")\n"
           "  endif()\nendif()\n"
           + setup + "add_library(" + name + "_process STATIC " + sources + ")\nset_target_properties(" + name +
           "_process PROPERTIES POSITION_INDEPENDENT_CODE ON)\n"
           "target_include_directories(" +
           name +
           "_process PUBLIC \"${CMAKE_CURRENT_SOURCE_DIR}\" \"${SPINAS_INCLUDE_DIR}\")\n"
           "target_link_libraries(" +
           name +
           "_process PUBLIC \"${SPINAS_LIBRARY}\")\n"
           "target_compile_features(" +
           name +
           "_process PUBLIC cxx_std_17)\n"
           "if(SPINAS_PRECISION STREQUAL LONG_DOUBLE)\n  target_compile_definitions(" +
           name +
           "_process PUBLIC WITH_LONG_DOUBLE)\n"
           "elseif(NOT SPINAS_PRECISION STREQUAL DOUBLE)\n  message(FATAL_ERROR \"Set SPINAS_PRECISION to "
           "the ABI of your SPINAS library.\")\nendif()\n"
           "add_executable(" +
           name + " main.cpp)\ntarget_link_libraries(" + name + " PRIVATE " + name +
           "_process)\n"
           "include(CTest)\nif(BUILD_TESTING)\n  add_test(NAME " +
           name + "_examples COMMAND " + name +
           ")\nendif()\n"
           "include(\"${CMAKE_CURRENT_SOURCE_DIR}/external.cmake\" OPTIONAL)\n";
}
std::string main_example(const std::string& name) {
    return "#include \"process.hpp\"\n#include <iostream>\nint main() {\n    hepcat_generated::" + name +
           " process;\n"
           "    auto incoming=process.incoming_legs();\n    auto "
           "energy=hepcat_spinas::example_center_of_mass_energy(process.masses(), incoming);\n"
           "    for(unsigned i=0; i<3; ++i) {\n        auto "
           "p=hepcat_spinas::make_example_momenta(process.masses(), incoming, energy, i);\n"
           "        process.set_momenta(p);\n        auto value=process.amp2();\n"
           "        if(!std::isfinite(value) || value<0) return 1;\n        std::cout << \"Point \" << i+1 "
           "<< \"  |M|^2 = \" << value << '\\n';\n    }\n}\n";
}
#include "numerical_adapter.inc"
} // namespace

graph_detail::graph_data prepare_numerical_graph(const model& vertices,
        const std::vector<spinas_component>& family, const spinas_export_options& options,
        spinas_project& project) {
    if (family.empty()) throw std::invalid_argument("No SPINAS components");
    plan p(vertices,options,family.front().particles);
    graph_builder graph(p,family.front().particles,options);
    compile_family(p,family,&graph);
    project=std::move(p.project);
    return std::move(graph.g);
}

spinas_project write_spinas_process(const fs::path& directory, const model& vertices,
                                    const std::vector<spinas_component>& family,
                                    const spinas_export_options& options) {
    if (family.empty())
        throw std::invalid_argument("no SPINAS components");
    auto& name = options.name;
    if (name.empty() || !std::isalpha(static_cast<unsigned char>(name[0])) ||
        !std::all_of(name.begin(), name.end(), [](unsigned char c) { return std::isalnum(c) || c == '_'; }))
        throw std::invalid_argument("expected a C++ process identifier");
    plan p(vertices, options, family.front().particles);
    const bool forced = options.numerical_method == NumericalMethod::Graph;
    if (forced && !p.optimized)
        throw std::invalid_argument("Readable source requires the compiled SPINAS backend");
    // Skip graph preparation for small families. For this screen alone,
    // bound every missing helicity by the largest supplied representative.
    // The actual decision below counts the generated rows individually.
    bool over_limit = false, estimate = false;
    if (options.numerical_method == NumericalMethod::Automatic && p.optimized) {
        std::size_t remaining = options.graph_leaf_threshold, largest = 0;
        for (const auto& row : family) {
            const auto count = row.expression.leaf_count();
            if (count >= remaining) {
                over_limit = true;
                break;
            }
            remaining -= count;
            largest = std::max(largest, count);
        }
        double rows = 1;
        for (const auto& leg : p.legs) rows *= leg.helicities.size();
        const double supplied = options.graph_leaf_threshold - remaining;
        estimate = supplied + std::max(0., rows - family.size()) * largest >= 250000.;
    }
    graph_detail::graph_data program;
    if (forced || over_limit || estimate) {
        try {
            // A rejected trial must leave the native parameter and spin plans
            // untouched. Reuse the candidate itself if the graph wins.
            spinas_project candidate;
            auto trial = prepare_numerical_graph(vertices, family, options, candidate);
            double instructions = 0;
            for (const auto& row : trial.rows) instructions += row.tape.operation_count();
            if (forced || over_limit || spinas_detail::prefer_graph(
                    instructions, trial.basis, p.has_higher_spin, p.expected_sums)) {
                program = std::move(trial);
                p.project = std::move(candidate);
                p.defaults.clear();
                for (auto z : program.defaults) p.defaults.emplace_back(z.re, z.im);
            }
        } catch (const graph_detail::unsupported&) {
            if (forced) throw;
        }
    }
    const bool graph = p.project.numerical_method == NumericalMethod::Graph;
    if (!graph) compile_family(p, family);
    p.project.directory = fs::absolute(directory);
    const fs::path templates = options.runtime_directory.empty()
                                   ? fs::path(__FILE__).parent_path().parent_path() / "source/internal/export"
                                   : options.runtime_directory;
    auto spinas = options.spinas_directory;
    if (spinas.empty()) {
        if (const char* env = std::getenv("SPINAS_ROOT"))
            spinas = env;
        else
            spinas = templates.parent_path().parent_path().parent_path().parent_path() / "spinas";
    }
    // Form and validate every output before opening any project source.
    const auto units = component_units(p.functions, options.compilation_unit_bytes);
    std::map<std::string, std::string> files{{"CMakeLists.txt", cmake(name, spinas, units.empty() ? 0 : units.back())},
                                             {"main.cpp", main_example(name)}};
    if (graph) {
        files.emplace("process.hcg",graph_detail::pack(program));
        graph_adapter(p,files);
        for (const char* file:{"numerical_runtime.hpp","numerical_archive.hpp","numerical_plan.hpp",
                               "numerical_kinematics.hpp","numerical_projection.hpp","numerical_tape.hpp"}) {
            auto path=fs::path(__FILE__).parent_path()/file;
            std::ifstream in(path,std::ios::binary);
            if (!in) throw std::runtime_error("Cannot read numerical runtime "+path.string());
            files.emplace(file,std::string(std::istreambuf_iterator<char>(in),{}));
        }
    } else {
        files.emplace("process.cpp",source(p,units));
        files.emplace("process.hpp",header(p));
    }
    strings runtime_files{"spinas-runtime.hpp", "spinas-validation.hpp"};
    if (!p.conditioned_components.empty())
        runtime_files.push_back("spinas-conditioning.hpp");
    for (const auto& file : runtime_files) {
        std::ifstream in(templates / file, std::ios::binary);
        if (!in)
            throw std::runtime_error("cannot read SPINAS runtime: " + (templates / file).string());
        files.emplace(file, std::string(std::istreambuf_iterator<char>(in), {}));
    }
    fs::create_directories(directory);
    for (auto& file : files)
        if (fs::exists(directory / file.first) && !options.overwrite)
            throw std::runtime_error("SPINAS output already exists: " + (directory / file.first).string());
    for (auto& file : files) {
        std::ofstream dest(directory / file.first, std::ios::binary);
        dest.exceptions(std::ios::badbit | std::ios::failbit);
        dest << file.second;
        dest.close();
    }
    return p.project;
}
} // namespace hepcat
