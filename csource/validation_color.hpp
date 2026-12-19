#pragma once
#include "validation_color_polynomial.hpp"
#include "residue.hpp"
#include <array>
#include <complex>
#include <set>
#include <optional>

namespace hepcat::validation_detail {

// Use B_a = 2 T_a (a < 8), B_8 = 2 sqrt(3) T_8. Every matrix entry and
// structure tensor in this orthogonal basis is a Gaussian integer. Contracting
// an adjoint color requires the inverse metric 1/4 or 1/12, including when
// summing external colors for a squared amplitude. No sqrt(3) enters a cut.
using color_number = std::complex<mpq_class>;
using color_matrix = std::array<std::array<std::complex<int>, 3>, 3>;
struct color_basis {
    std::array<color_matrix, 8> b{};
    int structure[8][8][8]{};
    color_basis() {
        const int left[] = {0, 0, 1}, right[] = {1, 2, 2}, even[] = {0, 3, 5}, odd[] = {1, 4, 6};
        for (int k = 0; k < 3; ++k) {
            auto i = left[k], j = right[k];
            b[even[k]][i][j] = b[even[k]][j][i] = 1;
            b[odd[k]][i][j] = {0, -1};
            b[odd[k]][j][i] = {0, 1};
        }
        b[2][0][0] = 1;
        b[2][1][1] = -1;
        b[7][0][0] = b[7][1][1] = 1;
        b[7][2][2] = -2;
        for (int x = 0; x < 8; ++x)
            for (int y = 0; y < 8; ++y)
                for (int z = 0; z < 8; ++z)
                    for (int i = 0; i < 3; ++i)
                        for (int j = 0; j < 3; ++j)
                            for (int k = 0; k < 3; ++k)
                                structure[x][y][z] +=
                                    2 * std::imag((b[x][i][j] * b[y][j][k] - b[y][i][j] * b[x][j][k]) *
                                                  b[z][k][i]);
    }
    static const color_basis& instance() {
        static const color_basis basis;
        return basis;
    }
    static int metric(int adjoint) { return adjoint == 7 ? 12 : 4; }
};

using color_pairing = std::vector<unsigned>;
using color_flows = std::map<color_pairing,color_number>;
color_number color_overlap(const color_flows& left, const color_flows& right, unsigned adjoints);

class color_network {
    enum class kind { delta, generator, structure, trace };
    struct tensor {
        kind type;
        std::vector<int> slots;
    };
    struct index {
        int dimension = 0, leg = -1, incidence = 0;
    };
    std::vector<tensor> tensors;
    std::vector<index> indices;
    std::vector<int> sums;
    // A sparse tensor can force the entire contraction to zero as soon as
    // its last index is assigned, even with other internal colors still free.
    std::vector<std::vector<std::size_t>> ready;
    bool supported(std::size_t depth, const std::vector<int>& values) const {
        for (auto i : ready[depth]) {
            const auto& t = tensors[i];
            auto color = [&](std::size_t j) { return values[t.slots[j]]; };
            if (t.type == kind::delta && color(0) != color(1)) return false;
            if (t.type == kind::structure && !color_basis::instance().structure[color(0)][color(1)][color(2)])
                return false;
            if (t.type == kind::generator &&
                color_basis::instance().b[color(2)][color(0)][color(1)] == std::complex<int>{}) return false;
        }
        return true;
    }

    color_number contract(const std::vector<int>& v) const {
        const auto& b = color_basis::instance();
        color_number product(1);
        for (const auto& t : tensors) {
            auto value = [&](size_t i) { return v[t.slots[i]]; };
            if (t.type == kind::delta) {
                if (value(0) != value(1))
                    return {};
                if (indices[t.slots[0]].dimension == 8)
                    product *= mpq_class(b.metric(value(0)));
            } else if (t.type == kind::structure) {
                int f = b.structure[value(0)][value(1)][value(2)];
                if (!f)
                    return {};
                product *= mpq_class(f);
            } else if (t.type == kind::generator) {
                auto g = b.b[value(2)][value(0)][value(1)];
                if (g == std::complex<int>{})
                    return {};
                product *= color_number(g.real(), g.imag());
            } else {
                std::array<std::array<color_number, 3>, 3> matrix{};
                for (int i = 0; i < 3; ++i)
                    matrix[i][i] = color_number(1);
                for (auto slot : t.slots) {
                    decltype(matrix) next{};
                    const auto& g = b.b[v[slot]];
                    for (int i = 0; i < 3; ++i)
                        for (int j = 0; j < 3; ++j)
                            for (int k = 0; k < 3; ++k)
                                if (g[k][j] != std::complex<int>{})
                                    next[i][j] += matrix[i][k] * color_number(g[k][j].real(), g[k][j].imag());
                    matrix = std::move(next);
                }
                product *= matrix[0][0] + matrix[1][1] + matrix[2][2];
            }
        }
        return product;
    }
    color_number sum(size_t next, std::vector<int>& values) const {
        if (next == sums.size())
            return contract(values);
        auto slot = sums[next], dim = indices[slot].dimension;
        color_number result{};
        for (int j = 0; j < dim; ++j) {
            values[slot] = j;
            if (!supported(next + 1, values)) continue;
            auto part = sum(next + 1, values);
            if (dim == 8)
                part /= mpq_class(color_basis::metric(j));
            result += part;
        }
        return result;
    }

  public:
    std::optional<color_flows> flows(const std::vector<int>& reps) const;
    color_network(const Algebra& a, const std::vector<int>& reps, const std::vector<Id>& factors) {
        std::map<Id, int> slots;
        auto constrain = [&](int slot, int dim) {
            auto& d = indices[slot].dimension;
            if ((dim != 3 && dim != 8) || (d && d != dim))
                throw residue_unsupported("incompatible SU(3) index dimension");
            d = dim;
        };
        for (Id factor : factors) {
            const auto& n = a.node(factor);
            auto name = short_head(n);
            auto type = name == "ColorDelta"       ? kind::delta
                        : name == "ColorGenerator" ? kind::generator
                        : name == "ColorStructure" ? kind::structure
                                                   : kind::trace;
            if ((type == kind::delta && n.args.size() != 2) ||
                ((type == kind::generator || type == kind::structure) && n.args.size() != 3))
                throw residue_unsupported("incorrect SU(3) tensor rank");
            auto& tensor = tensors.emplace_back(color_network::tensor{type, {}});
            for (Id arg : n.args) {
                auto [it, added] = slots.emplace(arg, indices.size());
                auto slot = it->second;
                if (added) {
                    auto& info = indices.emplace_back();
                    const auto& n = a.node(arg);
                    if (short_head(n) == "ColorIndex" && n.args.size() == 1) {
                        int leg = a.leg(n.args[0]);
                        if (leg <= 0 || size_t(leg) > reps.size())
                            throw residue_unsupported("missing external color representation");
                        info.leg = leg - 1;
                        constrain(slot, std::abs(reps[info.leg]));
                    } else if (short_head(n) == "colorInternalIndex" && n.args.size() == 2)
                        constrain(slot, a.leg(n.args[1]));
                    else if (n.compound)
                        throw residue_unsupported("unsupported color index " + a.format(arg));
                }
                ++indices[slot].incidence;
                if (type != kind::delta)
                    constrain(slot, type == kind::generator && tensor.slots.size() < 2 ? 3 : 8);
                tensor.slots.push_back(slot);
            }
        }
        bool changed = true;
        while (changed) {
            changed = false;
            for (const auto& tensor : tensors)
                if (tensor.type == kind::delta) {
                    int i = tensor.slots[0], j = tensor.slots[1];
                    if (indices[i].dimension && indices[j].dimension != indices[i].dimension) {
                        constrain(j, indices[i].dimension);
                        changed = true;
                    } else if (!indices[i].dimension && indices[j].dimension) {
                        constrain(i, indices[j].dimension);
                        changed = true;
                    }
                }
        }
        for (size_t i = 0; i < indices.size(); ++i) {
            const auto& idx = indices[i];
            if (!idx.dimension || (idx.leg < 0 && idx.incidence != 2))
                throw residue_unsupported("ambiguous or unpaired SU(3) index");
            if (idx.leg < 0)
                sums.push_back(i);
        }
        if (!sums.empty()) {
            ready.resize(sums.size() + 1);
            std::vector<std::size_t> assigned(indices.size(), 0);
            for (std::size_t j = 0; j < sums.size(); ++j) assigned[sums[j]] = j + 1;
            for (std::size_t i = 0; i < tensors.size(); ++i) {
                if (tensors[i].type == kind::trace) continue;
                std::size_t depth = 0;
                for (auto slot : tensors[i].slots) depth = std::max(depth, assigned[slot]);
                ready[depth].push_back(i);
            }
        }
    }
    // Contract a tree of adjoint structure tensors by following its nonzero
    // entries. Fix the output color of each child from its parent. The
    // internal inverse metric is absorbed exactly at that child. External
    // metric factors are deliberately left to the caller.
    using sparse_adjoint = std::vector<std::pair<std::size_t,int>>;
    std::optional<sparse_adjoint> adjoint_support(const std::vector<int>& reps) const {
        if (tensors.empty() || tensors.size() > 12 || sums.size()+1 != tensors.size()) return {};
        std::size_t count = 1;
        std::vector<std::size_t> stride(reps.size());
        for (std::size_t i = 0; i < reps.size(); ++i) {
            if (reps[i] == 1) continue;
            if (reps[i] != 8 || count > (1u << 21)/8) return {};
            stride[i] = count;
            count *= 8;
        }
        std::vector<bool> seen(reps.size());
        for (const auto& index : indices) {
            if (index.dimension != 8) return {};
            if (index.leg < 0) continue;
            if (std::size_t(index.leg) >= reps.size() || index.incidence != 1 || seen[index.leg]) return {};
            seen[index.leg] = true;
        }
        for (std::size_t i = 0; i < reps.size(); ++i)
            if (seen[i] != (reps[i] == 8)) return {};
        struct entry { int x, y, weight; };
        struct step {
            int parent, first, second;
            std::array<std::vector<entry>,8> children;
        };
        std::vector<step> order;
        std::set<int> assigned;
        std::vector<bool> used(tensors.size());
        const auto& basis = color_basis::instance();
        while (order.size() < tensors.size()) {
            bool found = false;
            for (std::size_t i = 0; i < tensors.size() && !found; ++i) {
                if (used[i]) continue;
                const auto& t = tensors[i];
                if (t.type != kind::structure && t.type != kind::delta) return {};
                for (std::size_t k = 0; k < t.slots.size(); ++k) {
                    const int parent = t.slots[k];
                    if (order.empty() ? indices[parent].leg < 0 : !assigned.count(parent)) continue;
                    const int first = t.slots[(k+1)%t.slots.size()];
                    const int second = t.type == kind::structure ? t.slots[(k+2)%3] : -1;
                    if (first == parent || first == second || second == parent ||
                        assigned.count(first) || assigned.count(second)) return {};
                    step next{parent,first,second,{}};
                    for (int p = 0; p < 8; ++p) {
                        const int metric = order.empty() ? 1 : basis.metric(p);
                        if (second < 0) {
                            next.children[p].push_back({p,0,basis.metric(p)/metric});
                            continue;
                        }
                        // Cycling the ordered slots of f preserves its sign.
                        for (int x = 0; x < 8; ++x) for (int y = 0; y < 8; ++y) {
                            const int f = basis.structure[p][x][y];
                            if (f % metric) return {};
                            if (f) next.children[p].push_back({x,y,f/metric});
                        }
                    }
                    assigned.insert(parent);
                    assigned.insert(first);
                    if (second >= 0) assigned.insert(second);
                    order.push_back(std::move(next));
                    used[i] = found = true;
                    break;
                }
            }
            if (!found) return {};
        }
        std::vector<int> values(indices.size());
        sparse_adjoint rows;
        auto walk = [&](auto&& self, std::size_t depth, int weight) -> bool {
            if (depth == order.size()) {
                if (rows.size() >= (1u << 20)) return false;
                std::size_t code = 0;
                for (std::size_t s = 0; s < indices.size(); ++s)
                    if (indices[s].leg >= 0) code += stride[indices[s].leg]*values[s];
                rows.emplace_back(code,weight);
                return true;
            }
            const auto& t = order[depth];
            for (const auto& e : t.children[values[t.parent]]) {
                values[t.first] = e.x;
                if (t.second >= 0) values[t.second] = e.y;
                if (!self(self,depth+1,weight*e.weight)) return false;
            }
            return true;
        };
        for (int p = 0; p < 8; ++p) {
            values[order.front().parent] = p;
            if (!walk(walk,0,1)) return {};
        }
        std::sort(rows.begin(),rows.end());
        std::size_t retained = 0;
        for (const auto& row : rows) {
            if (retained && rows[retained-1].first == row.first) rows[retained-1].second += row.second;
            else rows[retained++] = row;
        }
        rows.resize(retained);
        rows.erase(std::remove_if(rows.begin(),rows.end(),[](const auto& r) { return r.second == 0; }),rows.end());
        return rows;
    }

    // One factor of 1/sqrt(metric) per free adjoint occurrence restores
    // the conventional normalized Gell-Mann basis.
    std::vector<int> external_degrees(std::size_t legs) const {
        std::vector<int> degree(legs);
        for (const auto& idx : indices)
            if (idx.leg >= 0)
                degree[idx.leg] = idx.incidence;
        return degree;
    }
    color_number operator()(const std::vector<int>& colors) const {
        std::vector<int> values(indices.size());
        for (size_t i = 0; i < indices.size(); ++i)
            if (indices[i].leg >= 0)
                values[i] = colors.at(indices[i].leg);
        if (!sums.empty() && !supported(0, values)) return {};
        return sum(0, values);
    }
};

std::optional<std::vector<std::vector<color_number>>> independent_color_rows(
    const std::vector<color_network>& networks, const std::vector<int>& reps);

inline Id color_scalar(Algebra& a, const color_number& v) {
    if (v.imag() == 0)
        return a.exact(v.real());
    return a.add({a.exact(v.real()), a.mul({a.atom("I"), a.exact(v.imag())})});
}
struct projected_colors {
    // Leg 1 is the least significant digit in the mixed-radix color index.
    std::vector<std::vector<Id>> components;
    std::vector<size_t> assignment_component;
    std::vector<mpq_class> summed_metric;
};
class fundamental_color_projections {
    Algebra& a;
    const std::vector<int>& reps;

  public:
    fundamental_color_projections(Algebra& tree, const std::vector<int>& representations)
        : a(tree), reps(representations) {}
  private:
    // Select actual external color assignments whose rows span the weights
    // of every tensor in both the candidate and all its model targets. Row
    // operations act only on rational SU(3) constants, never amplitudes.
    static bool independent_row(std::map<size_t, std::vector<color_number>>& pivots,
                                std::vector<color_number> row) {
        const color_number zero{};
        for (const auto& [column, pivot] : pivots) {
            const auto factor = row[column];
            if (factor == zero) continue;
            for (size_t j = column; j < row.size(); ++j) row[j] -= factor * pivot[j];
        }
        const auto first = std::find_if(row.begin(), row.end(), [&](const auto& x) { return x != zero; });
        if (first == row.end()) return false;
        const auto column = size_t(first - row.begin());
        const auto divisor = *first;
        for (auto it = first; it != row.end(); ++it) *it /= divisor;
        pivots.emplace(column, std::move(row));
        return true;
    }

    projected_colors evaluate(const std::vector<Id>& roots, bool select_independent) const {
        color_polynomial pieces(a);
        if (std::none_of(roots.begin(), roots.end(), [&](Id x) { return pieces.contains_color(x); }))
            return {{roots}, {0}, {1}};
        std::size_t count = 1;
        for (int signed_dim : reps) {
            int dim = std::abs(signed_dim);
            if (dim != 1 && dim != 3 && dim != 8)
                throw residue_unsupported("unsupported external SU(3) representation");
            count = std::min(count * size_t(dim), size_t(1u << 21) + 1);
        }
        std::map<std::vector<Id>, size_t> index;
        std::vector<color_network> networks;
        std::vector<std::map<size_t, Id>> terms;
        for (Id root : roots) {
            // Rebuilding each growing sum for every occurrence of the same
            // color tensor retains all intermediate prefixes in the arena.
            // Accumulate the coefficients once per network and per root.
            std::map<size_t, std::vector<Id>> coefficients;
            for (auto& term : pieces.split(root, &a)) {
                if (root == a.integer(0)) continue;
                std::sort(term.tensors.begin(), term.tensors.end());
                auto [it, added] = index.emplace(term.tensors, networks.size());
                if (added)
                    networks.emplace_back(a, reps, term.tensors);
                coefficients[it->second].push_back(a.mul(std::move(term.coefficients)));
            }
            auto& grouped = terms.emplace_back();
            for (auto& [network, summands] : coefficients)
                grouped.emplace(network, a.add(std::move(summands)));
        }
        if (select_independent && count >= 4096) {
            if (auto basis = independent_color_rows(networks, reps)) {
                projected_colors out;
                for (const auto& row : *basis) {
                    auto& component = out.components.emplace_back();
                    for (const auto& grouped : terms) {
                        std::vector<Id> summands;
                        for (auto [network, coefficient] : grouped)
                            if (row[network] != color_number{})
                                summands.push_back(a.mul({color_scalar(a, row[network]), coefficient}));
                        component.push_back(a.add(std::move(summands)));
                    }
                }
                if (out.components.empty()) out.components.emplace_back(roots.size(), a.integer(0));
                return out;
            }
        }
        if (count > (1u << 21))
            throw residue_unsupported("external color tensor exceeds the exhaustive projection budget");
        // For a large adjoint tree, expand each tensor only once. Most
        // assignments vanish. Keep the external codes so full spin/color
        // exports and the linear residue tests use the same exact weights.
        const bool sparse = count > 65536;
        std::vector<std::vector<std::pair<std::size_t,int>>> rows;
        std::size_t rank_limit = networks.size();
        if (sparse) {
            rows.resize(count);
            std::size_t stored = 0;
            for (std::size_t i = 0; i < networks.size(); ++i) {
                const auto weights = networks[i].adjoint_support(reps);
                if (!weights || (stored += weights->size()) > (1u << 24))
                    throw residue_unsupported("color tensor exceeds the sparse adjoint projection budget");
                for (auto [code,value] : *weights) rows[code].emplace_back(i,value);
            }
            // Jacobi moves all branches onto the line between two fixed
            // external legs. There are at most (n-2)! orderings. Stop early
            // only once that many independent SU(3) rows have been proved.
            const auto n = std::count(reps.begin(),reps.end(),8);
            std::size_t bound = 1;
            for (int i = 2; i <= n-2; ++i) bound *= i;
            rank_limit = std::min(rank_limit,bound);
        }
        projected_colors out;
        std::map<size_t, std::vector<color_number>> pivots;
        std::map<std::vector<Id>, size_t> profiles, component_index;
        for (size_t k = 0; k < count; ++k) {
            if (sparse && select_independent && rows[k].empty()) continue;
            std::vector<int> colors(reps.size());
            mpq_class metric(1);
            size_t code = k;
            for (size_t i = 0; i < reps.size(); ++i) {
                int d = std::abs(reps[i]);
                colors[i] = code % d;
                code /= d;
                if (!select_independent && d == 8)
                    metric /= color_basis::metric(colors[i]);
            }
            std::vector<Id> weights;
            std::vector<color_number> exact_weights;
            if (sparse) {
                weights.assign(networks.size(),a.integer(0));
                for (auto [i,value] : rows[k]) weights[i] = a.integer(value);
            } else for (const auto& network : networks) {
                const auto weight = network(colors);
                weights.push_back(color_scalar(a, weight));
                if (select_independent) exact_weights.push_back(weight);
            }
            auto [p, new_profile] = profiles.emplace(weights, 0);
            if (sparse && new_profile && select_independent) {
                exact_weights.resize(networks.size());
                for (auto [i,value] : rows[k]) exact_weights[i] = color_number(value);
            }
            if (select_independent && (!new_profile || !independent_row(pivots, std::move(exact_weights))))
                continue;
            if (new_profile) {
                std::vector<Id> component;
                for (const auto& grouped : terms) {
                    std::vector<Id> summands;
                    for (auto [network, coefficient] : grouped)
                        summands.push_back(a.mul({weights[network], coefficient}));
                    component.push_back(a.add(std::move(summands)));
                }
                auto [c, added] = component_index.emplace(component, out.components.size());
                if (added) {
                    out.components.push_back(std::move(component));
                    out.summed_metric.emplace_back(0);
                }
                p->second = c->second;
            }
            if (select_independent) {
                if (pivots.size() == rank_limit) break;
                continue;
            }
            out.assignment_component.push_back(p->second);
            out.summed_metric[p->second] += metric;
        }
        if (select_independent && out.components.empty())
            out.components.emplace_back(roots.size(), a.integer(0));
        return out;
    }

  public:
    projected_colors components(const std::vector<Id>& roots) const { return evaluate(roots, false); }

    std::vector<std::vector<Id>> independent_components(const std::vector<Id>& roots) const {
        return evaluate(roots, true).components;
    }
    std::vector<std::vector<Id>> project(const std::vector<Id>& roots) const {
        return components(roots).components;
    }
};
} // namespace hepcat::validation_detail
