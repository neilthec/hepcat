#pragma once
#include "numerical_projection.hpp"
#include "numerical_kinematics.hpp"
#if __has_include("spinas-runtime.hpp")
#include "spinas-runtime.hpp"
#else
#include "../source/internal/export/spinas-runtime.hpp"
#endif
#include <memory>
#include <numeric>

namespace hepcat::graph_detail {

class evaluator {
  public:
    using momentum = kinematic_plan::momentum_type;
    using point = std::vector<momentum>;
    using spins = std::vector<int>;
    using values = std::vector<cdouble>;

  private:
    std::shared_ptr<const graph_data> data;
    kinematic_plan physics;
    std::vector<index> chains, traces;
    std::vector<bits> masks;
    std::vector<std::vector<bits>> orders;
    std::vector<spin_program> projections;
    unsigned columns = 0;
    std::vector<ldouble> masses_;
    values parameters, constants;
    bool ready = false, widths = true;
    struct state {
        kinematic_plan::workspace k;
        point external;
    };
    std::vector<state> states{1};
    struct workspace {
        values inputs, registers, coefficients, coherent;
        std::size_t bytes() const {
            return sizeof(cdouble) *
                   (inputs.capacity() + registers.capacity() + coefficients.capacity() + coherent.capacity());
        }
    };
    mutable workspace scratch;
    static cdouble as_complex(const number& z) {
        return {ldouble(z.re) / ldouble(z.re_den), ldouble(z.im) / ldouble(z.im_den)};
    }
    static cdouble compute(const scalar& s, const values& p, const values& c) {
        using f = function;
        if (s.op == f::literal)
            return as_complex(s.value);
        if (s.op == f::parameter)
            return p[s.x];
        if (s.op == f::pi)
            return std::acos(ldouble(-1));
        auto x = c[s.x];
        switch (s.op) {
        case f::add:
            return x + c[s.y];
        case f::multiply:
            return x * c[s.y];
        case f::power:
            return std::pow(x, c[s.y]);
        case f::root:
            return std::sqrt(x);
        case f::conjugate:
            return std::conj(x);
        case f::absolute:
            return std::abs(x);
        case f::real:
            return x.real();
        case f::imaginary:
            return x.imag();
        case f::sine:
            return std::sin(x);
        case f::cosine:
            return std::cos(x);
        case f::tangent:
            return std::tan(x);
        case f::exponential:
            return std::exp(x);
        case f::logarithm:
            return std::log(x);
        default:
            throw std::logic_error("Unknown model function");
        }
    }
    void initialize(state& s, const point& p) const {
        if (p.size() != masses_.size())
            throw std::invalid_argument("External momentum count");
        momentum balance{};
        ldouble scale = 1;
        for (std::size_t i = 0; i < p.size(); ++i) {
            const auto& q = p[i];
            const auto m2 = masses_[i] * masses_[i], e2 = q[0] * q[0];
            const auto diff = std::abs(hepcat_spinas::mass2(q) - m2);
            if (!(q[0] > 0) || !std::isfinite(diff) || diff > 1e-10L * std::max({ldouble(1), e2, m2}))
                throw std::invalid_argument("Invalid external mass shell");
            bool in = i == data->beam1 || i == data->beam2;
            if (in)
                scale += q[0];
            for (int j = 0; j < 4; ++j)
                balance[j] += in ? q[j] : -q[j];
        }
        for (auto v : balance)
            if (!std::isfinite(v) || std::abs(v) > 1e-10L * scale)
                throw std::invalid_argument("External momenta do not conserve momentum");
        s.external = p;
        physics.evaluate(s.k, p.data(), masses_.data(), p.size());
    }
    cdouble propagator(const input& v, const state& s) const {
        cdouble m = constants[v.y];
        cdouble den = s.k.mass2(v.x) - m * m;
        const auto& labels = data->momenta[v.x];
        if (data->stable && labels.size() == 2) {
            auto i = std::abs(labels[0]) - 1, j = std::abs(labels[1]) - 1;
            if (data->mass[j] != 0)
                std::swap(i, j);
            if (!data->mass[j] && i != j) {
                const auto dot = hepcat_spinas::radiation_invariant(s.external[i], s.external[j], masses_[i]);
                den = (masses_[i] - m) * (masses_[i] + m) + ((labels[0] < 0) == (labels[1] < 0) ? dot : -dot);
            }
        }
        if (widths && v.z)
            den += cdouble(0, 1) * m * constants[v.z];
        return den;
    }
    cdouble read(const input& v, const state& s, bits spin) const {
        switch (v.op) {
        case kind::constant:
            return constants[v.x];
        case kind::dot:
            return s.k.dot(v.x, v.y);
        case kind::propagator:
            return propagator(v, s);
        case kind::trace:
            return s.k.traces[traces[v.x]];
        case kind::chain:
            return s.k.chains[chains[v.x]][2 * bool(spin & v.left) + bool(spin & v.right)];
        }
        throw std::logic_error("Unknown numerical graph input");
    }
    const row& select(const spins& spin, bool fixed = false) const {
        if (!ready)
            throw std::logic_error("Call set_momenta first");
        if (spin.size() != masks.size())
            throw std::invalid_argument("Incorrect spin count");
        for (const auto& r : data->rows) {
            std::size_t i = 0;
            while (i < spin.size() && (masks[i] || (fixed && !r.helicities[i]) || r.helicities[i] == spin[i]))
                ++i;
            if (i == spin.size())
                return r;
        }
        throw std::invalid_argument("Unavailable helicity");
    }
    void evaluate(const row& r, bits spin, bits changed, std::size_t lanes, bool first, bool cached) const {
        auto& w = scratch;
        if (first) {
            w.inputs.resize(r.inputs.size() * lanes);
            w.registers.resize((cached ? r.tape.cache_size() : r.tape.workspace_size()) * lanes);
            w.coefficients.resize(data->basis * lanes);
        }
        for (std::size_t i = 0; i < r.inputs.size(); ++i) {
            auto& v = r.inputs[i];
            if (!first && !((v.left | v.right) & changed))
                continue;
            for (std::size_t k = 0; k < lanes; ++k)
                w.inputs[i * lanes + k] = read(v, states[k], spin);
        }
        auto in = w.inputs.data(), reg = w.registers.data(), out = w.coefficients.data();
        if (!cached)
            r.tape.evaluate_batch(in, lanes, reg, out);
        else if (lanes > 1)
            r.tape.evaluate_cached_batch(in, lanes, reg, out, changed, first);
        else if (first)
            r.tape.evaluate_cached(in, reg, out);
        else
            r.tape.evaluate_cached(in, reg, out, changed);
    }
    // The two columns of a longitudinal vector are coherent alternatives.
    // Sum them before taking norms, for every independent color coefficient.
    const values& polarized(const row& r, const spins& spin) const {
        ldouble norm = r.sign;
        bits base = 0;
        std::vector<std::vector<bits>> choices;
        for (std::size_t i = 0; i < masks.size(); ++i) {
            if (!masks[i])
                continue;
            const int rank = data->ranks[i], s = spin[i];
            hepcat_spinas::check_spin(rank, s);
            if (s == rank)
                base |= masks[i];
            else if (s != -rank) {
                norm *= hepcat_spinas::spinor_normalization(rank, s);
                choices.emplace_back();
                for (const auto& a : hepcat_spinas::spinor_assignments(rank, s)) {
                    bits v = 0, bit = masks[i] & -masks[i];
                    for (int j : a) {
                        if (j > 0)
                            v |= bit;
                        bit <<= 1;
                    }
                    choices.back().push_back(v);
                }
            }
        }
        if (choices.empty()) {
            evaluate(r, base, 0, 1, true, false);
            if (r.sign < 0)
                for (auto& z : scratch.coefficients)
                    z = -z;
            return scratch.coefficients;
        }
        scratch.coherent.assign(data->basis, cdouble{});
        bool first = true;
        bits previous = 0;
        auto recurse = [&](auto& self, std::size_t i, bits current) -> void {
            if (i < choices.size()) {
                for (auto v : choices[i])
                    self(self, i + 1, current | v);
                return;
            }
            evaluate(r, current, current ^ previous, 1, first, true);
            first = false;
            previous = current;
            for (index j = 0; j < data->basis; ++j)
                scratch.coherent[j] += scratch.coefficients[j];
        };
        recurse(recurse, 0, base);
        for (auto& z : scratch.coherent)
            z *= norm;
        return scratch.coherent;
    }
    ldouble squared(const cdouble* b, std::size_t lanes) const {
        if (data->metric.empty())
            return std::norm(*b);
        ldouble total = 0;
        const auto n = data->basis;
        for (std::size_t i = 0; i < n; ++i) {
            cdouble z = b[i * lanes];
            for (std::size_t j = i + 1; j < n; ++j)
                z += as_complex(data->metric[i * n + j]) * b[j * lanes];
            total += as_complex(data->metric[i * n + i]).real() * std::norm(z);
        }
        return total;
    }
    // Project by the number of upper columns per leg. Gray order changes
    // one column at a time so independent parts of the tape remain valid.
    void sum(const row& r, std::size_t lanes, ldouble* totals) const {
        if (!columns) {
            evaluate(r, 0, 0, lanes, true, false);
            for (std::size_t k = 0; k < lanes; ++k)
                totals[k] += squared(scratch.coefficients.data() + k, lanes);
            return;
        }
        const auto id = &r - data->rows.data();
        const auto& program = projections[id];
        if (program.workspace_size()) {
            for (std::size_t k = 0; k < lanes; ++k) {
                auto get = [&](index i, bool left, bool right) {
                    const auto& v = r.inputs[i];
                    return read(v, states[k], (left ? v.left : 0) | (right ? v.right : 0));
                };
                auto square = [&](const cdouble* b) { return squared(b, 1); };
                totals[k] +=
                    program.sum<cdouble, ldouble>(scratch.registers, scratch.coefficients, get, square);
            }
            return;
        }
        const auto& order = orders[id];
        const bool binary = std::all_of(data->ranks.begin(), data->ranks.end(), [](int j) { return j <= 1; });
        const auto stride = lanes * data->basis;
        std::size_t states_count = 1;
        if (!binary) {
            for (int rank : data->ranks) {
                if (states_count > scratch.coherent.max_size() / stride / (rank + 1))
                    throw std::length_error("Spin projection too large");
                states_count *= rank + 1;
            }
            scratch.coherent.assign(states_count * stride, cdouble{});
        }
        bits spin = 0;
        for (bits t = 0; t < (bits(1) << columns); ++t) {
            const auto change = t ? order[__builtin_ctzll(t)] : 0;
            spin ^= change;
            evaluate(r, spin, change, lanes, t == 0, true);
            const auto* b = scratch.coefficients.data();
            if (binary) {
                for (std::size_t k = 0; k < lanes; ++k)
                    totals[k] += squared(b + k, lanes);
            } else {
                std::size_t slot = 0;
                for (std::size_t i = 0; i < masks.size(); ++i)
                    slot = slot * (data->ranks[i] + 1) + __builtin_popcountll(spin & masks[i]);
                auto dest = scratch.coherent.data() + slot * stride;
                for (std::size_t j = 0; j < stride; ++j)
                    dest[j] += b[j];
            }
        }
        if (binary)
            return;
        for (std::size_t i = 0; i < states_count; ++i) {
            ldouble norm = 1;
            auto idx = i;
            for (auto it = data->ranks.rbegin(); it != data->ranks.rend(); ++it) {
                if (*it > 1)
                    norm *= hepcat_spinas::spinor_normalization(*it, 2 * int(idx % (*it + 1)) - *it);
                idx /= *it + 1;
            }
            auto dest = scratch.coherent.data() + i * stride;
            for (std::size_t k = 0; k < lanes; ++k)
                totals[k] += norm * norm * squared(dest + k, lanes);
        }
    }
    cdouble fixed_color(const values& b, const row& r, const std::vector<unsigned>& external) const {
        if (external.empty() && data->metric.empty())
            return b.front();
        if (external.size() != masks.size())
            throw std::invalid_argument("External color count");
        ldouble norm = 1;
        std::size_t address = 0;
        for (std::size_t i = external.size(); i--;) {
            const auto color = external[r.permutation[i]];
            const unsigned dim = data->dimensions[i];
            if (color >= dim)
                throw std::out_of_range("External color index");
            if (dim == 8)
                norm /= color == 7 ? std::sqrt(ldouble(12)) : ldouble(2);
            address = address * dim + color;
        }
        if (data->metric.empty())
            return b.front();
        cdouble total{};
        if (!data->profiles.empty()) {
            auto offset = std::size_t(data->profiles[address]) * b.size();
            for (std::size_t i = 0; i < b.size(); ++i)
                total += as_complex(data->weights[offset + i]) * b[i];
            return norm * total;
        }
        // Fundamental indices come first, then two ends per adjoint.
        std::vector<unsigned> colors;
        for (int dim : {3, 8})
            for (std::size_t i = 0; i < external.size(); ++i)
                if (data->dimensions[i] == dim)
                    colors.push_back(external[r.permutation[i]]);
        const auto open = std::size_t(std::count(data->dimensions.begin(), data->dimensions.end(), 3));
        for (const auto& line : data->lines) {
            auto factor = as_complex(line.factor);
            bits visited = 0;
            for (std::size_t i = 0; i < line.pairs.size(); ++i) {
                if (visited & (bits(1) << i))
                    continue;
                visited |= bits(1) << i;
                const bool trace = i >= open;
                cdouble sum{};
                for (unsigned start = 0; start < (trace ? 3u : 1u); ++start) {
                    unsigned value = trace ? start : colors[i];
                    auto j = trace ? i : line.pairs[i];
                    cdouble weight = 1;
                    while (j >= open) {
                        visited |= (bits(1) << j) | (bits(1) << (j ^ 1));
                        auto col = colors[open + (j - open) / 2];
                        const auto& step = data->steps[(2 * col + (j % 2)) * 3 + value];
                        value = step.next;
                        weight *= as_complex(step.weight);
                        j = line.pairs[j ^ 1];
                        if (j == i)
                            break;
                    }
                    visited |= bits(1) << j;
                    if (value == (trace ? start : colors[j]))
                        sum += weight;
                }
                factor *= sum;
                if (factor == cdouble{})
                    break;
            }
            total += factor * b[line.basis];
        }
        return norm * total;
    }

  public:
    explicit evaluator(std::shared_ptr<const graph_data> d) : data(std::move(d)) {
        if (!data)
            throw std::invalid_argument("Missing numerical graph");
        for (int rank : data->ranks) {
            masks.push_back(((bits(1) << rank) - 1) << columns);
            columns += rank;
        }
        for (auto& v : data->momenta)
            physics.momentum(v);
        auto endpoint = [&](const end& e) {
            return kinematic_plan::endpoint{e.leg, e.angle, e.upper, bool(data->mass[e.leg])};
        };
        for (auto& c : data->chains)
            chains.push_back(physics.chain(endpoint(c.left), c.insertions, endpoint(c.right), c.minus));
        for (auto& t : data->traces)
            traces.push_back(physics.trace(t));
        physics.finish();
        for (const auto& r : data->rows) {
            orders.push_back(r.tape.spin_order(columns));
            if (columns >= 4 && data->spin_budget)
                projections.emplace_back(r, masks, data->spin_budget);
            else
                projections.emplace_back();
        }
        values defaults;
        for (auto& z : data->defaults)
            defaults.push_back(as_complex(z));
        set_parameters(defaults);
    }
    const values& get_parameters() const { return parameters; }
    const std::vector<ldouble>& masses() const { return masses_; }
    void set_parameters(const values& params) {
        if (params.size() != data->defaults.size())
            throw std::invalid_argument("Wrong parameter count");
        for (auto z : params)
            if (!hepcat_spinas::finite_complex(z))
                throw std::invalid_argument("Nonfinite parameter");
        values c;
        c.reserve(data->constants.size());
        for (auto& s : data->constants) {
            auto z = compute(s, params, c);
            if (!hepcat_spinas::finite_complex(z))
                throw std::invalid_argument("Nonfinite model expression");
            c.push_back(z);
        }
        std::vector<ldouble> m;
        for (auto id : data->mass) {
            auto x = hepcat_spinas::checked_mass(c[id]);
            if (x == 0 && masks[m.size()])
                throw std::invalid_argument("External spin representation changed");
            m.push_back(x);
        }
        ready = false;
        parameters = params;
        constants = std::move(c);
        masses_ = std::move(m);
    }
    void set_widths_enabled(bool enable) {
        if (widths != enable)
            ready = false;
        widths = enable;
    }
    void set_momenta(const point& p) {
        ready = false;
        initialize(states.front(), p);
        ready = true;
    }
    cdouble amp(const spins& s, const std::vector<unsigned>& colors = {}) const {
        const auto& r = select(s);
        return fixed_color(polarized(r, s), r, colors);
    }
    ldouble amp_squared(const spins& s) const {
        const auto& r = select(s);
        return squared(polarized(r, s).data(), 1);
    }
    ldouble fixed_helicity_spin_sum(const spins& s) const {
        const auto& r = select(s, true);
        ldouble result = 0;
        sum(r, 1, &result);
        return result;
    }
    ldouble spin_sum() const {
        if (!ready)
            throw std::logic_error("Call set_momenta first");
        ldouble result = 0;
        for (const auto& r : data->rows)
            sum(r, 1, &result);
        return result;
    }
    ldouble amp2() const { return spin_sum() * ldouble(data->normalization); }
    // Point lanes are independent. A batch invalidates the scalar point.
    std::vector<ldouble> amp2_batch(const std::vector<point>& points) {
        ready = false;
        std::vector<ldouble> totals(points.size());
        std::size_t live = 1;
        for (const auto& r : data->rows)
            live = std::max(live, r.inputs.size() + r.tape.cache_size());
        const std::size_t width = std::clamp<std::size_t>((32u << 20) / sizeof(cdouble) / live, 1, 8);
        for (std::size_t first = 0; first < points.size(); first += width) {
            auto count = std::min(points.size() - first, width);
            if (states.size() < count)
                states.resize(count);
            for (std::size_t k = 0; k < count; ++k)
                initialize(states[k], points[first + k]);
            for (const auto& r : data->rows)
                sum(r, count, totals.data() + first);
        }
        for (auto& x : totals)
            x *= ldouble(data->normalization);
        return totals;
    }
    std::size_t operation_count() const {
        std::size_t n = 0;
        for (const auto& r : data->rows)
            n += r.tape.operation_count();
        return n;
    }
    std::size_t projected_rows() const {
        return std::count_if(projections.begin(), projections.end(),
                             [](const auto& p) { return p.workspace_size() != 0; });
    }
    std::size_t workspace_bytes() const { return scratch.bytes(); }
};
} // namespace hepcat::graph_detail
