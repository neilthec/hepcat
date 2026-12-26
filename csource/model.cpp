#include "model.hpp"
#include "sewing_model.hpp"
#include "model_expression.hpp"
#include "model_orbit.hpp"
#include "generation_plan.hpp"
#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <set>
#include <stdexcept>
#include <unordered_map>

namespace hepcat {
namespace fs = std::filesystem;
std::shared_ptr<sewing_cache> new_sewing_cache();
namespace {
using fields = std::vector<std::string>;
std::string trim(std::string_view s) {
    auto begin = s.find_first_not_of(" \t\r\n"), end = s.find_last_not_of(" \t\r\n");
    return begin == s.npos ? std::string() : std::string(s.substr(begin, end - begin + 1));
}
std::string read_file(const fs::path& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open model file " + path.string());
    std::ostringstream out;
    out << in.rdbuf();
    if (in.bad()) throw std::runtime_error("cannot read model file " + path.string());
    return out.str();
}
// The particle and helicity multiset identifies a row even when the table
// is reorganized. Keep the original slot order inside the actual amplitude.
fields signature(fields legs) {
    std::sort(legs.begin(), legs.end());
    return legs;
}

struct sewing_flags {
    bool declared = false;
    std::size_t count = 0;
    std::set<fields> four;

    void parse(const std::string& key, std::istream& in) {
        std::string token, extra;
        if (key == "SewingModel") {
            if (declared || !(in >> token) || in >> extra)
                throw std::invalid_argument("Expected a single SewingModel declaration with a row count");
            const auto end = token.data() + token.size();
            const auto parsed = std::from_chars(token.data(), end, count);
            if (parsed.ec != std::errc{} || parsed.ptr != end)
                throw std::invalid_argument("SewingModel expects a nonnegative integer");
            declared = true;
        } else if (key == "Sewing4") {
            fields legs(4);
            if (!declared || !(in >> legs[0] >> legs[1] >> legs[2] >> legs[3]) || in >> extra)
                throw std::invalid_argument("Sewing4 requires SewingModel and four particle labels");
            if (!four.insert(signature(std::move(legs))).second)
                throw std::invalid_argument("Duplicate Sewing4 input");
        }
    }

    // Complete the check only after reading any declared three- or four-point
    // parts. A deliberately bounded read through three must still work.
    void mark(std::vector<model_vertex>& vertices, std::size_t maximum) const {
        if (!declared || count != four.size())
            throw std::invalid_argument("SewingModel count disagrees with Sewing4 declarations");
        std::set<fields> found, cubics;
        for (auto& v : vertices) {
            if (v.legs.size() == 3) {
                if (v.pending_constructive_derivation || !cubics.insert(signature(v.legs)).second)
                    throw std::invalid_argument("Pending or ambiguous cubic sewing input");
            } else if (v.legs.size() == 4) {
                auto key = signature(v.legs);
                if (!four.count(key)) continue;
                if (v.pending_constructive_derivation || !found.insert(std::move(key)).second)
                    throw std::invalid_argument("Pending or ambiguous Sewing4 input");
                v.sewing_input = true;
            }
        }
        if (maximum >= 3 && cubics.empty())
            throw std::invalid_argument("SewingModel requires cubic amplitudes");
        if (maximum >= 4 && found.size() != count)
            throw std::invalid_argument("Sewing4 refers to a missing amplitude");
    }
};

struct amplitude_parts {
    std::size_t legs, files, rows;
};
void declare_parts(const std::string& line, std::vector<amplitude_parts>& parts) {
    std::istringstream tokens(line);
    std::string word;
    tokens >> word; // AmplitudeParts
    auto positive = [&]() {
        if (!(tokens >> word)) throw std::invalid_argument("incomplete AmplitudeParts declaration");
        std::size_t value = 0;
        const auto end = word.data() + word.size();
        const auto parsed = std::from_chars(word.data(), end, value);
        if (parsed.ec != std::errc{} || parsed.ptr != end || !value)
            throw std::invalid_argument("AmplitudeParts expects positive decimal integers");
        return value;
    };
    const amplitude_parts batch{positive(), positive(), positive()};
    if (batch.legs < 3 || batch.files > batch.rows || tokens >> word)
        throw std::invalid_argument("invalid AmplitudeParts multiplicity, file count or row count");
    for (const auto& existing : parts)
        if (batch.legs == existing.legs)
            throw std::invalid_argument("duplicate AmplitudeParts multiplicity");
    parts.push_back(batch);
}
template <class F>
void read_rows(const fs::path& path, bool require_separator, F handle,
               std::vector<amplitude_parts>* parts = nullptr, bool part_file = false) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open model file " + path.string());
    std::string line;
    size_t number = 0;
    bool header = true;
    while (std::getline(in, line)) {
        ++number;
        const auto start = line.find_first_not_of(" \t\r");
        if (start == std::string::npos) continue;
        if (line.compare(start, part_file ? 6 : 4, part_file ? "======" : "====") == 0) return;
        if ((parts || part_file) && line.compare(start, 6, "Sewing") == 0) {
            const auto end = line.find_first_of(" \t\r|", start);
            const auto key = line.substr(start, end - start);
            if ((key == "SewingModel" || key == "Sewing4") &&
                (part_file || !header || line.find('|') != line.npos))
                throw std::invalid_argument(path.string() + ": sewing flags belong in the main amplitude header");
        }
        constexpr std::string_view directive = "AmplitudeParts";
        if ((parts || part_file) && line.compare(start, directive.size(), directive) == 0 &&
            (start + directive.size() == line.size() ||
             std::string_view(" \t\r|").find(line[start + directive.size()]) != std::string_view::npos)) {
            try {
                if (part_file || !header || line.find('|') != line.npos)
                    throw std::invalid_argument("AmplitudeParts must be in the main amplitude file header");
                declare_parts(line, *parts);
            } catch (const std::exception& e) {
                throw std::invalid_argument(path.string() + ":" + std::to_string(number) + ": " + e.what());
            }
            continue;
        }
        if (line.find('|') == std::string::npos) continue;
        header = false;
        fields row;
        size_t i = 0;
        while (i < line.size()) {
            size_t j = line.find('|', i);
            row.push_back(trim(std::string_view(line).substr(i, j == std::string::npos ? j : j - i)));
            if (j == std::string::npos) break;
            i = j + 1;
        }
        if (!line.empty() && line.back() == '\r' && line.size() >= 2 && line[line.size() - 2] == '|')
            row.pop_back();
        try {
            handle(row);
        } catch (const std::exception& e) {
            throw std::invalid_argument(path.string() + ":" + std::to_string(number) + ": " + e.what());
        }
    }
    if (in.bad()) throw std::runtime_error("cannot read model file " + path.string());
    if (require_separator) throw std::invalid_argument(path.string() + ": missing final separator");
}
bool identifier(const std::string& s) {
    auto alpha = [](unsigned char c) { return std::isalpha(c) || c == '_'; };
    return !s.empty() && alpha(s.front()) &&
           std::all_of(s.begin() + 1, s.end(), [&](unsigned char c) { return alpha(c) || std::isdigit(c); });
}
// A native scope is a non-secret fingerprint of a directory and its two scalar
// tables. Prefix lengths distinguish the fields even when the file text is empty.
// An importing caller can supply its existing Wolfram scope instead.
std::string fingerprint(const fields& inputs) {
    std::uint64_t lo = 0x243f6a8885a308d3ULL, hi = 0x13198a2e03707344ULL;
    auto byte = [&](unsigned char x) {
        lo = (lo ^ x) * 1099511628211ULL;
        hi = (hi + x + lo) * 0x9e3779b185ebca87ULL;
        hi = (hi << 27) | (hi >> 37);
    };
    auto append = [&](const std::string& input) {
        std::uint64_t length = input.size();
        for (int i = 0; i < 8; ++i) {
            byte(length & 255);
            length >>= 8;
        }
        for (unsigned char c : input)
            byte(c);
    };
    for (const auto& item : inputs) append(item);
    std::ostringstream out;
    out << std::hex << std::setfill('0') << std::setw(16) << hi << std::setw(16) << lo;
    return out.str();
}
std::string native_scope(const fs::path& vars, const fs::path& funcs) {
    return "native-" + fingerprint({fs::absolute(vars).lexically_normal().parent_path().string(),
                                    read_file(vars), read_file(funcs)});
}

std::string sewing_digest(const fs::path& dir, unsigned number, unsigned arity,
                          const std::string& rows) {
    auto file = [&](const std::string& stem) {
        return read_file(dir / (stem + std::to_string(number) + ".mdl"));
    };
    return fingerprint({std::to_string(arity), file("prtcls"), file("vars"), file("func"), rows});
}

void append_row(std::string& text, const fields& row) {
    for (std::size_t i = 0; i < row.size(); ++i) {
        if (i) text += " | ";
        text += row[i];
    }
    text += '\n';
}

// Extract the original factor and spinor expression in slot order, including
// rows supplied in declared parts. Never copy the complete catalog or use
// the formatted display expression as a model wire format.
std::string sewing_rows(const fs::path& table, unsigned arity, const std::vector<fields>& selected) {
    std::string text;
    std::size_t index = 0;
    auto select = [&](const fields& row) {
        if (row[0] == "P1" || row[0].find('%') != std::string::npos || row.size() < 5) return;
        fields names;
        for (std::size_t k=0; k+2<row.size(); ++k)
            if (!row[k].empty()) names.push_back(row[k]);
        if (names.size() != arity || index == selected.size() || names != selected[index]) return;
        names.resize(4);
        names.push_back(row[row.size()-2]);
        names.push_back(row.back());
        append_row(text,names);
        ++index;
    };
    std::vector<amplitude_parts> parts;
    read_rows(table, true, select, &parts);
    for (const auto& part : parts) {
        if (part.legs != arity) continue;
        for (std::size_t n=1; n<=part.files; ++n)
            read_rows(table.parent_path() / (table.stem().string() + "." + std::to_string(arity) + "." +
                      std::to_string(n) + ".mdl"), true, select, nullptr, true);
    }
    if (index != selected.size()) throw std::runtime_error("Could not recover every selected sewing row");
    return text;
}

int int_field(const Algebra& a, Id x) {
    mpq_class q;
    if (!a.number(x, q) || q.get_den() != 1 || !q.get_num().fits_sint_p())
        throw std::invalid_argument("expected integer particle field");
    return q.get_num().get_si();
}
bool feynman_tensor(const Algebra& a, Id id) {
    const auto& n = a.node(id);
    if (n.head == "Mom" || n.head == "MomProd" || n.head == "ConstructiveDiagrams`DiracWord" ||
        n.head.rfind("ConstructiveDiagrams`Lorentz", 0) == 0)
        return true;
    return std::any_of(n.args.begin(), n.args.end(), [&](Id x) { return feynman_tensor(a, x); });
}
bool has_lorentz_index(const Algebra& a, Id id) {
    const auto& n = a.node(id);
    if (n.head == "ConstructiveDiagrams`LorentzIndex") return true;
    return std::any_of(n.args.begin(), n.args.end(), [&](Id x) { return has_lorentz_index(a, x); });
}
} // namespace

struct model::data {
    // A construction-local overlay owns its parent for the lifetime of its node IDs.
    std::shared_ptr<const data> parent;
    Algebra arena;
    explicit data(std::shared_ptr<const data> source, bool keep_vertices = true)
        : parent(std::move(source)), arena(&parent->arena), scope(parent->scope),
          particles(parent->particles), by_label(parent->by_label), tensor_auxiliaries(parent->tensor_auxiliaries),
          variables(parent->variables), functions(parent->functions),
          feynman(parent->feynman), maximum_multiplicity(parent->maximum_multiplicity),
          physical_poles_only(parent->physical_poles_only), prefer_physical_poles(parent->prefer_physical_poles),
          transverse_boundary_zero(parent->transverse_boundary_zero) {
        if (keep_vertices) vertices = parent->vertices;
    }

    std::string scope;
    fs::path origin;
    std::vector<model_particle> particles;
    std::unordered_map<std::string, size_t> by_label;
    std::unordered_map<std::string, model_particle> tensor_auxiliaries;
    std::vector<model_vertex> vertices;
    std::vector<model_parameter> variables, functions;
    bool feynman;
    unsigned sewing_arity = 0;
    bool flagged = false;
    std::size_t flagged_rows = 0;
    std::string sewing_self, sewing_peer;
    std::size_t maximum_multiplicity = std::numeric_limits<std::size_t>::max();
    bool physical_poles_only = false;
    bool prefer_physical_poles = false;
    std::set<std::size_t> transverse_boundary_zero;
    const model_particle& find(const std::string& name) const {
        auto it = by_label.find(name);
        if (it != by_label.end()) return particles[it->second];
        auto aux = tensor_auxiliaries.find(name);
        if (aux != tensor_auxiliaries.end()) return aux->second;
        throw std::invalid_argument("unknown model particle: " + name);
    }
    int lorentz_rank(std::string name) const {
        if (auto i = by_label.find(name); i != by_label.end()) {
            const auto& p = particles[i->second];
            return p.auxiliary == "T" ? 2 : (p.spin2 == 2 ? 1 : 0);
        }
        // CalcHEP's ghost, Goldstone and tensor auxiliary fields can be
        // implicit extensions of a field declared in the particle file.
        if (name.size() > 2 && name[name.size() - 2] == '.' &&
            std::string("fcCt").find(name.back()) != std::string::npos) {
            const auto& p = find(name.substr(0, name.size() - 2));
            return name.back() == 't' && p.spin2 == 2 ? 2 : 0;
        }
        throw std::invalid_argument("unknown Feynman vertex field: " + name);
    }
    void check_indices(const model_vertex& row) const {
        const auto& a = arena;
        std::vector<int> ranks;
        for (const auto& leg : row.legs)
            ranks.push_back(lorentz_rank(leg));
        const auto& root = a.node(row.expression);
        auto inspect = [&](Id term) {
            mpq_class v;
            if (a.number(term, v) && !v) return;
            std::vector<std::array<int, 2>> counts(ranks.size());
            auto walk = [&](auto&& self, Id t, bool contracted = false) -> void {
                const auto& n = a.node(t);
                if (n.head == "ConstructiveDiagrams`LorentzIndex" || n.head == "Mom") {
                    if (!contracted || n.args.empty())
                        throw std::invalid_argument("uncontracted Lorentz or momentum slot");
                    int leg = a.leg(n.args[0]);
                    if (leg < 1 || size_t(leg) > counts.size())
                        throw std::invalid_argument("Lorentz or momentum slot outside vertex");
                    if (n.head != "Mom") ++counts[leg - 1][n.args.size() == 2];
                    return;
                }
                if (n.head == "Power" && has_lorentz_index(a, n.args[0]) && a.leg(n.args[1]) != 1)
                    throw std::invalid_argument("invalid Lorentz tensor power");
                bool in_tensor = contracted || n.head == "ConstructiveDiagrams`DiracWord" ||
                                 n.head == "ConstructiveDiagrams`LorentzMetric" ||
                                 n.head == "ConstructiveDiagrams`LorentzMomentum" ||
                                 n.head == "ConstructiveDiagrams`LorentzScalarProduct";
                for (Id child : n.args)
                    self(self, child, in_tensor);
            };
            walk(walk, term);
            for (size_t i = 0; i < ranks.size(); ++i)
                if (counts[i][0] != (ranks[i] >= 1) || counts[i][1] != (ranks[i] >= 2))
                    throw std::invalid_argument("Lorentz slots do not match the vertex fields");
        };
        if (root.head == "Plus")
            for (Id term : root.args)
                inspect(term);
        else
            inspect(row.expression);
    }
    data() : feynman(false) {}
    data(const fs::path& dir, unsigned number, std::string supplied_scope, std::size_t maximum,
         bool refresh_flags = false)
        : maximum_multiplicity(maximum) {
        auto file = [&](std::string_view stem) {
            return dir / (std::string(stem) + std::to_string(number) + ".mdl");
        };
        feynman = !fs::exists(file("amps")) && fs::exists(file("lgrng"));
        std::size_t sewing_rows = 0;
        std::string sewing_text;
        sewing_flags flags;
        if (!feynman) {
            std::ifstream amplitudes(file("amps"));
            for (std::string line; std::getline(amplitudes, line) && line.find('|') == line.npos;) {
                std::istringstream directive(line);
                std::string key, extra;
                if (directive >> key && key == "VanishingTransverseBoundary") {
                    int legs;
                    if (!(directive >> legs) || legs < 5 || directive >> extra)
                        throw std::invalid_argument("Expected VanishingTransverseBoundary followed by a multiplicity >= 5");
                    transverse_boundary_zero.insert(static_cast<std::size_t>(legs));
                }
                if (!refresh_flags) flags.parse(key, directive);
                if (key == "SewingInputs") {
                    if (sewing_arity || !(directive >> sewing_arity >> sewing_rows >> sewing_self >> sewing_peer)
                        || (sewing_arity != 3 && sewing_arity != 4) || sewing_arity > maximum
                        || (sewing_arity == 3 && !sewing_rows) || directive >> extra)
                        throw std::invalid_argument("Invalid or truncated SewingInputs declaration");
                }
                if (trim(line) == "Amplitudes [PhysicalPolesOnly]") physical_poles_only = true;
                if (trim(line) == "Amplitudes [PreferPhysicalPoles]") prefer_physical_poles = true;
            }
        }
        if (flags.declared && sewing_arity)
            throw std::invalid_argument("A restricted sewing file cannot also be a SewingModel catalog");
        scope = supplied_scope.empty() ? native_scope(file("vars"), file("func"))
                                       : std::move(supplied_scope);
        if (scope.find_first_of("\"\\\r\n") != scope.npos)
            throw std::invalid_argument("invalid model parameter scope");
        Id scope_id = arena.atom("\"" + scope + "\"");
        auto parse = [&](const std::string& s, const std::vector<bool>& massive = std::vector<bool>{}) {
            return model_detail::parse_expression(arena, s, scope_id, massive, feynman);
        };
        auto read_parameters = [&](bool derived, std::vector<model_parameter>& target) {
            read_rows(file(derived ? "func" : "vars"), !feynman, [&](const fields& row) {
                if (row.front() == "Name") return;
                if (row.size() < 2 || (!feynman && row.size() != (derived ? 2 : 3)))
                    throw std::invalid_argument("malformed parameter row");
                if (!identifier(row[0])) throw std::invalid_argument("invalid parameter name");
                std::string expression = row[1], comment = row.size() > 2 ? row[2] : "";
                if (derived || feynman)
                    if (auto p = expression.find('%'); p != expression.npos) {
                        comment = trim(expression.substr(p + 1));
                        expression.resize(p);
                    }
                Id symbol = arena.call("ModelParameter",
                                       {arena.atom("\"" + row[0] + "\""), scope_id, arena.atom("\"Real\"")});
                Id value = parse(expression);
                if (feynman && feynman_tensor(arena, value))
                    throw std::invalid_argument("expected scalar parameter");
                target.push_back({row[0], symbol, value, std::move(comment)});
            });
        };
        read_parameters(false, variables);
        read_parameters(true, functions);
        read_rows(file("prtcls"), !feynman, [&](const fields& row) {
            if (row.front().find("Full") != std::string::npos &&
                row.front().find("Name") != std::string::npos)
                return;
            if (row.size() != 11 || row[1].empty() || row[2].empty())
                throw std::invalid_argument("expected eleven particle fields");
            Id mass = parse(row[5]);
            if (feynman && arena.node(mass).head != "ModelParameter" && mass != arena.integer(0))
                throw std::invalid_argument("expected a mass parameter or zero");
            auto index = particles.size();
            auto insert = [&](const std::string& label) {
                if (!by_label.emplace(label, index).second)
                    throw std::invalid_argument("repeated particle label: " + label);
            };
            insert(row[1]);
            if (row[2] != row[1]) insert(row[2]);
            particles.push_back({row[0], row[1], row[2], int_field(arena, parse(row[3])),
                                 int_field(arena, parse(row[4])), arena.format(mass), row[6],
                                 int_field(arena, parse(row[7])), row[8], row[9], row[10]});
        });
        if (particles.empty()) throw std::invalid_argument("empty particle model");
        auto read_vertex = [&](const fields& row, std::size_t part_legs = 0) {
            if (row[0] == "P1" || row[0].find('%') != std::string::npos) return;
            if (row.size() < 5 || (feynman && row.size() != 6))
                throw std::invalid_argument("invalid vertex arity");
            std::vector<bool> massive;
            model_vertex v{};
            for (size_t i = 0; i < row.size() - 2; ++i) {
                if (row[i].empty()) {
                    if (i < 3) throw std::invalid_argument("missing required particle label");
                    continue;
                }
                if (!feynman) massive.push_back(find(row[i]).mass != "0");
                v.legs.push_back(row[i]);
            }
            if (part_legs && v.legs.size() != part_legs)
                throw std::invalid_argument("amplitude multiplicity differs from AmplitudeParts declaration");
            if (sewing_arity) {
                if (v.legs.size() != sewing_arity)
                    throw std::invalid_argument("Wrong multiplicity in restricted sewing table");
                append_row(sewing_text, row);
            }
            if (v.legs.size() > maximum_multiplicity) return;
            v.factor = parse(row[row.size() - 2]);
            if (feynman && feynman_tensor(arena, v.factor))
                throw std::invalid_argument("non-scalar Feynman factor");
            auto expression = feynman ? row.back().substr(0, row.back().find('%')) : row.back();
            v.pending_constructive_derivation = !feynman && expression.compare(0, 30, "PendingConstructiveDerivation:") == 0;
            v.expression = v.pending_constructive_derivation
                ? arena.atom("PendingConstructiveDerivation") : parse(expression, massive);
            if (feynman) {
                check_indices(v);
                for (const auto& label : v.legs) {
                    if (by_label.count(label) || label.size() < 3 ||
                        label.compare(label.size() - 2, 2, ".t") != 0)
                        continue;
                    const auto& p = find(label.substr(0, label.size() - 2));
                    if (p.spin2 == 2 && p.mass == "0")
                        tensor_auxiliaries.emplace(label, model_particle{p.description + " contact auxiliary",
                                                                         label, label, 0, 4, "0", "0",
                                                                         p.color, "T", label, label});
                }
            }
            vertices.push_back(std::move(v));
        };
        const auto table = file(feynman ? "lgrng" : "amps");
        std::vector<amplitude_parts> parts;
        origin = fs::absolute(table).lexically_normal();
        read_rows(table, !feynman, read_vertex, feynman ? nullptr : &parts);
        if (sewing_arity && (!parts.empty() || vertices.size() != sewing_rows ||
                sewing_self != sewing_digest(dir, number, sewing_arity, sewing_text)))
            throw std::invalid_argument("Sewing table is incomplete or changed. Regenerate the pair.");
        // Stream additional rows into the same algebra and parameter scope.
        // Lower-point users never need to open the higher multiplicities.
        for (const auto& batch : parts) {
            if (batch.legs > maximum_multiplicity) continue;
            const auto before = vertices.size();
            const auto prefix = table.stem().string() + "." + std::to_string(batch.legs) + ".";
            for (std::size_t i = 0; i < batch.files; ++i) {
                const auto path = dir / (prefix + std::to_string(i + 1) + ".mdl");
                const auto start = vertices.size();
                read_rows(path, true, [&](const fields& row) { read_vertex(row, batch.legs); }, nullptr, true);
                if (vertices.size() == start)
                    throw std::invalid_argument(path.string() + ": empty amplitude part");
            }
            if (vertices.size() - before != batch.rows)
                throw std::invalid_argument(table.string() + ": wrong number of amplitude rows for multiplicity " +
                                            std::to_string(batch.legs));
        }
        if (flags.declared) {
            flags.mark(vertices, maximum);
            flagged = true;
            flagged_rows = flags.count;
        }
    }
};

model::model(const fs::path& directory, unsigned number, std::string scope)
    : model(directory, number, std::move(scope), std::numeric_limits<std::size_t>::max()) {}

model::model(const fs::path& directory, unsigned number, std::string scope, std::size_t maximum_multiplicity)
    : data_(std::make_shared<data>(directory, number, std::move(scope), maximum_multiplicity)) {
    // Keep a single preparation per immutable input model. A truncated
    // table can omit an independent scalar quartic, so do not infer a
    // complete elementary model from a three-point-only read.
    if (!is_feynman() && !data_->sewing_arity && (has_sewing_flags() || maximum_multiplicity>=4))
        sewing_cache_ = new_sewing_cache();
}
// Regenerate a minimal conserved current when only an elementary expression
// and its external masses are available. A complete algebraic comparison
// with the input is required before its current identity can be used.
const std::vector<model_particle>& model::particles() const { return data_->particles; }
const std::vector<model_vertex>& model::vertices() const { return data_->vertices; }
const std::vector<model_parameter>& model::variables() const { return data_->variables; }
const std::vector<model_parameter>& model::functions() const { return data_->functions; }
const model_particle& model::particle(const std::string& label) const { return data_->find(label); }
std::string model::antiparticle(const std::string& name) const {
    const auto& p = particle(name);
    return p.name == name ? p.antiname : p.name;
}
model model::with_factorization_amplitude(const std::vector<std::string>& legs,
                                           const amp_expression& complete) const {
    if (is_feynman() || legs.size() < 4 || legs.size() != complete.particle_count())
        throw std::invalid_argument("Expected a complete higher-point amplitude with one mass per leg");
    for (const auto& row : vertices())
        if (row.legs.size() == legs.size() && std::is_permutation(legs.begin(), legs.end(), row.legs.begin()))
            throw std::invalid_argument("A factorization amplitude already exists for these particles");

    auto table = std::make_shared<model::data>(data_);
    auto& arena = table->arena;
    const auto masses = complete.import_masses(arena);
    for (std::size_t i = 0; i < legs.size(); ++i)
        if (masses.at(i) != arena.parse(particle(legs[i]).mass))
            throw std::invalid_argument("Factorization amplitude mass mismatch at leg " + std::to_string(i + 1));

    // The external slots already include identical-fermion antisymmetry.
    // Only a fitted contact needs to undo the diagram's vertex placement.
    table->vertices.push_back({legs, arena.integer(1), complete.import_into(arena)});
    table->maximum_multiplicity = std::max(table->maximum_multiplicity, legs.size());
    return model(std::move(table));
}

model add_local_remainder(const model& source, const std::vector<std::string>& legs, const amp_expression& local) {
    auto data = std::make_shared<model::data>(source.data_);
    auto& a = data->arena;
    data->maximum_multiplicity = std::max(data->maximum_multiplicity, legs.size());
    Id correction = validation_detail::import_expression(a, local);
    auto match = std::find_if(data->vertices.rbegin(), data->vertices.rend(), [&](const auto& row) {
        return row.legs.size() == legs.size() && std::is_permutation(legs.begin(), legs.end(), row.legs.begin());
    });
    const auto index = match == data->vertices.rend() ? data->vertices.size()
                                                     : static_cast<std::size_t>(std::distance(match, data->vertices.rend()) - 1);
    if (index == data->vertices.size()) data->vertices.push_back({legs, a.integer(1), a.integer(0)});
    model result(data);
    // The fit used external labels. Undo the actual diagram placement before
    // storing the correction in model slots, including permutations of equal
    // bosons. A contact and its seed can each depend on this choice off shell.
    const auto external = generation::direct_vertex_slots(result, index, legs);
    std::vector<Id> slots(legs.size());
    for (std::size_t j = 0; j < external.size(); ++j) slots.at(external[j] - 1) = a.integer(j + 1);
    auto& row = data->vertices[index];
    row.expression = a.add({model_detail::relabel_external(a, correction, slots), a.mul({row.factor, row.expression})});
    row.factor = a.integer(1);
    return result;
}

Id model_detail::relabel_external(Algebra& arena, Id root, const std::vector<Id>& labels) {
    std::unordered_map<Id, Id> memo;
    std::function<Id(Id)> visit = [&](Id id) -> Id {
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& n = arena.node(id);
        if (!n.compound) return id;
        const auto head = n.head.substr(n.head.find_last_of('`') + 1);
        auto args = n.args;
        auto slot = [&](std::size_t i) {
            const Id old = args.at(i);
            args[i] = arena.node(old).head == "Multiparticle" ? visit(old) : labels.at(arena.leg(old)-1);
        };
        if (head == "Spinor" || head == "SpinorHat") {
            if (arena.node(args.at(0)).head == "\"Xi\"") return id;
            slot(args.size() == 5 ? 3 : 2);
            if (args.size() >= 4) args.back() = visit(args.back());
        } else if (head == "ColorIndex" || head == "VectorSpinIndex" || head == "Mom" ||
                   head == "MomHat" || head == "MomQ" || head == "Mass") {
            slot(0);
        } else if (head == "MomProd" || head == "Mandelstahm" || head == "xFactor" ||
                   head == "xTildeFactor" || head == "Multiparticle") {
            for (std::size_t i = 0; i < args.size(); ++i) slot(i);
            if (head == "Multiparticle")
                std::sort(args.begin(), args.end(), [&](Id a, Id b) { return arena.leg(a) < arena.leg(b); });
        } else if (head == "colorInternalIndex" || head == "ColorInternalIndex" || head == "ModelParameter") {
            return id;
        } else {
            for (auto& arg : args) arg = visit(arg);
        }
        const Id out = args == n.args ? id : arena.call(n.head, std::move(args));
        memo.emplace(id, out);
        return out;
    };
    return visit(root);
}
amp_expression model::retrieve_amplitude(const std::vector<std::string>& process) const {
    if (process.size() > data_->maximum_multiplicity)
        throw std::out_of_range("Requested amplitude is above this model's loaded multiplicity");
    if (is_feynman()) throw std::invalid_argument("retrieve_amplitude requires a constructive model");
    const model_vertex* match = nullptr;
    bool exact = false, ambiguous = false;
    for (const auto& row : vertices()) {
        if (row.legs.size() != process.size()) continue;
        const bool same = row.legs == process;
        if (exact && !same) continue;
        if (!same && !std::is_permutation(row.legs.begin(), row.legs.end(), process.begin())) continue;
        ambiguous = match && same == exact;
        exact = same;
        match = &row;
    }
    if (ambiguous) throw std::invalid_argument("multiple model amplitudes match the requested particles");

    std::vector<std::string> masses;
    for (const auto& leg : process) masses.push_back(particle(leg).mass);
    amp_expression result("0", masses);
    if (!match) return result;
    if (match->pending_constructive_derivation)
        throw std::domain_error("Stored amplitude is pending a constructive derivation");
    Algebra arena(&algebra());
    Id root = arena.mul({match->factor, model_detail::expand_leg_orbit(arena, match->expression)});
    if (!exact) {
        // Match successive identical particles in their original order. The
        // stored expression already carries the identical-fermion antisymmetry.
        std::vector<Id> labels;
        std::vector<bool> used(process.size());
        for (const auto& leg : match->legs) {
            std::size_t i = 0;
            while (used[i] || process[i] != leg) ++i;
            used[i] = true;
            labels.push_back(arena.integer(i + 1));
        }
        root = model_detail::relabel_external(arena, root, labels);
    }
    result.set_from(arena, root);
    return result;
}
const Algebra& model::algebra() const { return data_->arena; }
const std::string& model::parameter_scope() const { return data_->scope; }
bool model::prefers_physical_poles() const { return data_->prefer_physical_poles; }
bool model::requires_physical_poles() const { return data_->physical_poles_only; }
bool model::has_vanishing_transverse_boundary(std::size_t legs) const {
    return data_->transverse_boundary_zero.count(legs) != 0;
}
bool model::is_feynman() const { return data_->feynman; }
bool model::is_sewing_cubic() const { return data_->sewing_arity == 3; }
bool model::is_sewing_four_point() const { return data_->sewing_arity == 4; }

bool model::has_sewing_flags() const { return data_->flagged; }

model model::sewing_inputs() const {
    if (!has_sewing_flags())
        throw std::invalid_argument("A catalog with SewingModel flags is required");
    if (data_->maximum_multiplicity < (data_->flagged_rows ? 4u : 3u))
        throw std::invalid_argument("Load the catalog through all required sewing inputs");
    auto selected = std::make_shared<data>(data_, false);
    for (const auto& row : vertices()) {
        if (row.legs.size() != 3 && !row.sewing_input) continue;
        selected->vertices.push_back(row);
        selected->vertices.back().sewing_input = false;
    }
    selected->maximum_multiplicity = 4;
    return model(selected);
}

model model::without_sewing_flags() const {
    if (!has_sewing_flags()) return model(data_);
    auto plain = std::make_shared<data>(data_);
    plain->origin = data_->origin;
    for (auto& row : plain->vertices) row.sewing_input = false;
    return model(plain);
}

model model::scaled_vertices(const std::vector<std::pair<std::size_t,double>>& weights) const {
    if (is_feynman() || has_sewing_flags() || is_sewing_cubic() || is_sewing_four_point())
        throw std::invalid_argument("Scale vertices before building a sewing model");
    auto view=std::make_shared<data>(data_);
    auto& a=view->arena;
    std::set<std::size_t> seen;
    for (const auto& [i,w]:weights) {
        auto& row=view->vertices.at(i);
        if (!std::isfinite(w) || !seen.insert(i).second)
            throw std::invalid_argument("Nonfinite or repeated vertex weight");
        row.factor=a.mul({a.exact(mpq_class(w)),row.factor});
    }
    return model(view);
}

bool model::same_catalog(const model& other) const {
    return data_ == other.data_ || (!data_->origin.empty() && data_->origin == other.data_->origin);
}

model model::cubic_inputs(const model& four) const {
    if (is_feynman() || four.is_feynman() || parameter_scope() != four.parameter_scope())
        throw std::invalid_argument("Sewing needs two constructive tables in the same parameter scope");
    if ((data_->sewing_arity || four.data_->sewing_arity) &&
        (!is_sewing_cubic() || !four.is_sewing_four_point() ||
         data_->sewing_self != four.data_->sewing_peer || data_->sewing_peer != four.data_->sewing_self))
        throw std::invalid_argument("Expected a matching pair of cubic and four-point sewing files");
    if (four.data_->maximum_multiplicity < 4)
        throw std::invalid_argument("Cannot match sewing inputs without loading the four-point table");
    model result = *this;
    if (is_sewing_cubic() || has_sewing_flags() || std::any_of(vertices().begin(), vertices().end(),
            [](const auto& v) { return v.legs.size() != 3; })) {
        auto subset = std::make_shared<data>(data_, false);
        for (const auto& row : vertices())
            if (row.legs.size() == 3) subset->vertices.push_back(row);
        result = model(std::move(subset));
    }
    if (result.vertices().empty() || std::any_of(result.vertices().begin(), result.vertices().end(),
            [](const auto& v) { return v.pending_constructive_derivation; }))
        throw std::invalid_argument("Expected a complete nonempty cubic input table");
    return result;
}

model sewing_validation_model(const sewing_model& source, const model* lower) {
    const auto& base = lower ? *lower : source.four_point;
    if (base.is_feynman() || base.parameter_scope() != source.elementary.parameter_scope())
        throw std::invalid_argument("Residues need constructive amplitudes in the sewing parameter scope");
    // The explicit validation table takes precedence, including pending rows.
    // Borrow its arena. Copy only missing low-point nodes from the two seeds.
    auto key = [](fields v) { std::sort(v.begin(), v.end()); return v; };
    std::set<fields> supplied;
    for (const auto& row : base.vertices())
        if (row.legs.size() <= 4) supplied.insert(key(row.legs));
    std::shared_ptr<model::data> data;
    auto append = [&](const model& input, std::size_t n) {
        std::unordered_map<Id,Id> imported;
        auto copy = [&](auto&& self, Id id) -> Id {
            if (auto it = imported.find(id); it != imported.end()) return it->second;
            const auto& node = input.algebra().node(id);
            auto args = node.args;
            for (auto& child : args) child = self(self,child);
            return imported[id] = data->arena.raw(node.head,std::move(args),node.compound);
        };
        for (const auto& vertex : input.vertices()) {
            if (vertex.legs.size() != n || supplied.count(key(vertex.legs))) continue;
            auto row = vertex;
            if (!data) data = std::make_shared<model::data>(base.data_);
            row.factor = copy(copy,row.factor);
            row.expression = copy(copy,row.expression);
            data->vertices.push_back(std::move(row));
        }
    };
    append(source.elementary, 3);
    if (lower) append(source.four_point, 4);
    model result = base;
    if (!data && base.data_->sewing_arity) data = std::make_shared<model::data>(base.data_);
    if (data) {
        data->maximum_multiplicity = std::max<std::size_t>(4, data->maximum_multiplicity);
        result = model(std::move(data));
    }
    return result;
}

std::size_t update_sewing_flags(const fs::path& directory, unsigned elementary_number,
                                unsigned catalog_number) {
    const auto table = directory / ("amps" + std::to_string(catalog_number) + ".mdl");
    if (!fs::is_regular_file(fs::symlink_status(table)))
        throw std::invalid_argument("Expected a regular amplitude catalog: " + table.string());
    const auto original_time = fs::last_write_time(table);
    const auto original_size = fs::file_size(table);

    // Ignore even stale marks while rediscovering the inputs. No higher-point
    // part files are opened, and existing marks never restrict the matching.
    const model catalog(std::make_shared<model::data>(directory, catalog_number, "", 4, true));
    if (catalog.is_sewing_cubic() || catalog.is_sewing_four_point())
        throw std::invalid_argument("Update a complete catalog, not a restricted sewing file");
    const auto elementary = elementary_number == catalog_number ? catalog
        : model(directory, elementary_number, {}, 4);
    const auto matched = make_sewing_model(elementary, catalog);
    sewing_flags flags{true, matched.inputs.size(), {}};
    for (const auto& names : matched.inputs) flags.four.insert(signature(names));
    auto checked = catalog.vertices();
    flags.mark(checked, 4);
    auto cubics = [](const model& m) {
        std::set<fields> result;
        for (const auto& v : m.vertices())
            if (v.legs.size() == 3) result.insert(signature(v.legs));
        return result;
    };
    if (cubics(elementary) != cubics(catalog))
        throw std::invalid_argument("Elementary and catalog three-point inputs differ");

    // Rewrite just the declarations, retaining the original line endings and
    // copying the (potentially very large) body byte-for-byte as a stream.
    std::ifstream in(table, std::ios::binary);
    std::string header, original, line;
    std::streampos body = 0;
    while (std::getline(in, line)) {
        if (line.find('|') != line.npos) break;
        std::istringstream tokens(line);
        std::string word;
        tokens >> word;
        line += '\n';
        original += line;
        if (word != "SewingModel" && word != "Sewing4") header += line;
        body = in.tellg();
    }
    if (!in || line.find('|') == line.npos)
        throw std::runtime_error("Missing amplitude rows in " + table.string());
    const auto newline = !line.empty() && line.back() == '\r' ? "\r\n" : "\n";
    header += "SewingModel " + std::to_string(flags.count) + newline;
    for (const auto& names : matched.inputs) {
        header += "Sewing4";
        for (const auto& name : names) header += " " + name;
        header += newline;
    }
    if (header == original) return flags.count;
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto stage = directory / (".sewing-flags-" + std::to_string(nonce));
    if (!fs::create_directory(stage)) throw std::runtime_error("Cannot stage sewing flags");
    try {
        const auto temporary = stage / table.filename();
        std::ofstream out(temporary, std::ios::binary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        in.seekg(body);
        out << header << in.rdbuf();
        out.close();
        if (fs::file_size(temporary) != original_size - original.size() + header.size() ||
            fs::last_write_time(table) != original_time || fs::file_size(table) != original_size)
            throw std::runtime_error("Catalog changed while computing sewing flags");
        fs::permissions(temporary, fs::status(table).permissions());
        fs::rename(temporary, table);
        fs::remove(stage);
    } catch (...) {
        std::error_code ignored;
        fs::remove_all(stage, ignored);
        throw;
    }
    return flags.count;
}

void write_sewing_model(const fs::path& directory, unsigned elementary_number,
                        unsigned four_number, const fs::path& output) {
    if (output.empty() || fs::exists(fs::symlink_status(output)))
        throw std::invalid_argument("Specify a new sewing model directory");
    const model elementary(directory, elementary_number, {}, 4);
    const model four = elementary_number == four_number ? elementary : model(directory, four_number, {}, 4);
    const auto selected = make_sewing_model(elementary, four);
    std::vector<fields> cubics;
    for (const auto& v : elementary.vertices())
        if (v.legs.size() == 3) cubics.push_back(v.legs);
    auto source = [&](const std::string& name, unsigned number) {
        return directory / (name + std::to_string(number) + ".mdl");
    };
    const auto cubic_rows = sewing_rows(source("amps", elementary_number), 3, cubics);
    const auto four_rows = sewing_rows(source("amps", four_number), 4, selected.inputs);
    auto target = output;
    while (target.filename().empty()) target = target.parent_path();
    const auto parent = target.parent_path();
    if (!parent.empty()) fs::create_directories(parent);
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto stage = parent / (".sewing-" + std::to_string(nonce));
    if (!fs::create_directory(stage)) throw std::runtime_error("Could not create a private sewing directory");
    try {
        for (const auto& stem : {"prtcls","vars","func","extlib"}) {
            for (unsigned i : {1u,2u}) {
                const auto file = source(stem, i == 1 ? elementary_number : four_number);
                if (std::string_view(stem) == "extlib" && !fs::exists(file)) continue;
                fs::copy_file(file, stage / (stem + std::to_string(i) + ".mdl"));
            }
        }
        const auto cubic_id = sewing_digest(stage,1,3,cubic_rows);
        const auto four_id = sewing_digest(stage,2,4,four_rows);
        auto write = [&](unsigned index, const model& input, const std::string& text, std::size_t count,
                         const std::string& self, const std::string& peer) {
            std::ofstream out(stage / ("amps" + std::to_string(index) + ".mdl"));
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out << (index == 1 ? "Cubic sewing interactions\n" : "Complete four-point sewing inputs\n")
                << "SewingInputs " << index+2 << ' ' << count << ' ' << self << ' ' << peer << '\n';
            if (input.requires_physical_poles()) out << "Amplitudes [PhysicalPolesOnly]\n";
            else if (input.prefers_physical_poles()) out << "Amplitudes [PreferPhysicalPoles]\n";
            else out << "Amplitudes\n";
            out << "P1 | P2 | P3 | P4 | Factor | Amplitude/Factor\n" << text << "======\n";
            out.close();
        };
        write(1, elementary, cubic_rows, cubics.size(), cubic_id, four_id);
        write(2, four, four_rows, selected.inputs.size(), four_id, cubic_id);
        // Check markers, counts, fingerprints and scopes before publishing either file.
        const model left(stage,1), right(stage,2);
        if (!left.is_sewing_cubic() || !right.is_sewing_four_point() ||
            left.parameter_scope() != right.parameter_scope())
            throw std::runtime_error("Could not reload the generated sewing model");
        if (fs::exists(fs::symlink_status(target))) throw std::runtime_error("Sewing destination already exists");
        fs::rename(stage,target);
    } catch (...) {
        std::error_code ignored;
        fs::remove_all(stage, ignored);
        throw;
    }
}
} // namespace hepcat
