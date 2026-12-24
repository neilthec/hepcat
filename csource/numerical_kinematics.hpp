#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "spinas.h"

namespace hepcat::graph_detail {

// The plan contains only instructions and indices. Each evaluator owns its
// SPINAS particles and transient values, so a finished plan can be shared.
class kinematic_plan {
  public:
    using id = std::uint32_t;
    using momentum_type = std::array<ldouble, 4>;
    struct endpoint {
        std::size_t leg; // zero-based physical slot
        bool angle, upper, massive;
    };
    struct workspace {
        std::vector<momentum_type> momenta;
        // Slots 2*(left spin > 0) + (right spin > 0), zero for a massless index.
        std::vector<std::array<cdouble, 4>> chains;
        std::vector<cdouble> traces;

        ldouble dot(id i, id j) const {
            const auto &p = momenta[i], &q = momenta[j];
            return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3];
        }
        ldouble mass2(id i) const { return dot(i, i); }

      private:
        friend class kinematic_plan;
        std::vector<spinas::particle> particles;
        std::vector<std::array<cdouble, 4>> matrices;
        std::vector<std::array<cdouble, 2>> spinors;
    };

    // The sign of each one-based label includes momentum crossing. A sum
    // becomes a matrix directly. No on-shell condition is imposed on it.
    id momentum(const std::vector<int>& labels) {
        for (int label : labels)
            if (label == 0 || label == std::numeric_limits<int>::min())
                throw std::invalid_argument("invalid signed momentum label");
        auto [it, fresh] = builder().momenta.try_emplace(labels, index(momenta_.size()));
        if (fresh)
            momenta_.push_back(labels);
        return it->second;
    }

    // The caller supplies the endpoint crossing phase separately from the
    // signs on insertions. Reuse each left spinor times its matrix prefix.
    id chain(endpoint left, const std::vector<id>& insertions, endpoint right, bool minus = false) {
        if ((left.angle != right.angle) != (insertions.size() % 2 != 0))
            throw std::invalid_argument("inconsistent chain endpoint chiralities");
        id bra = spinor(left, true);
        for (std::size_t k = 0; k < insertions.size(); ++k) {
            const id m = matrix(insertions[k], left.angle == (k % 2 != 0));
            auto [it, fresh] = builder().prefixes.try_emplace(std::make_pair(bra, m), next_slot());
            if (fresh) {
                for (id s = 0; s <= left.massive; ++s)
                    prefixes_.push_back({next_slot(), bra + s, m});
            }
            bra = it->second;
        }
        const id ket = spinor(right, false);
        auto [it, fresh] =
            builder().chains.try_emplace(std::make_tuple(bra, ket, minus), index(chains_.size()));
        if (fresh)
            chains_.push_back({bra, ket, left.massive, right.massive, minus});
        return it->second;
    }

    id trace(const std::vector<id>& insertions) {
        if (insertions.size() % 2)
            throw std::invalid_argument("odd chiral spinor trace");
        std::vector<id> word;
        for (std::size_t k = 0; k < insertions.size(); ++k)
            word.push_back(matrix(insertions[k], k % 2 != 0));
        auto [it, fresh] = builder().traces.try_emplace(word, index(traces_.size()));
        if (fresh)
            traces_.push_back(std::move(word));
        return it->second;
    }

    std::size_t momentum_count() const { return momenta_.size(); }
    std::size_t chain_count() const { return chains_.size(); }
    std::size_t trace_count() const { return traces_.size(); }
    std::size_t prefix_count() const { return prefixes_.size(); }
    std::size_t endpoint_count() const { return endpoints_.size(); }
    std::size_t matrix_count() const { return matrices_.size(); }

    void finish() { build_.reset(); }

    template <class Archive> void archive(Archive& a) {
        a(momenta_, matrices_, endpoints_, prefixes_, chains_, traces_);
    }

    // unpack() validates the stored instructions before exposing them.
    // Writing an archive must leave even an unfinished plan untouched.
    void validate() {
        check_indices();
        finish();
    }

    void evaluate(workspace& w, const momentum_type* p, const ldouble* masses, std::size_t n) const {
        if (n && (!p || !masses))
            throw std::invalid_argument("missing external particle data");
        w.momenta.resize(momenta_.size());
        w.matrices.resize(matrices_.size());
        w.spinors.resize(endpoints_.size() + prefixes_.size());
        w.chains.resize(chains_.size());
        w.traces.resize(traces_.size());

        for (std::size_t i = 0; i < momenta_.size(); ++i) {
            momentum_type sum{};
            for (const int label : momenta_[i]) {
                const std::size_t leg = (label > 0 ? label : -label) - 1;
                if (leg >= n)
                    throw std::out_of_range("momentum label exceeds external leg count");
                for (int j = 0; j < 4; ++j)
                    sum[j] += label > 0 ? p[leg][j] : -p[leg][j];
            }
            w.momenta[i] = sum;
        }
        for (std::size_t i = 0; i < matrices_.size(); ++i) {
            const auto& op = matrices_[i];
            const spinas::cmatrix m(w.momenta[op.momentum].data(), op.upper);
            w.matrices[i] = {m.get(0, 0), m.get(0, 1), m.get(1, 0), m.get(1, 1)};
        }
        if (!endpoints_.empty()) {
            w.particles.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                w.particles[i].set_mass(masses[i]);
                w.particles[i].set_momentum(p[i].data());
            }
        }
        for (const auto& op : endpoints_) {
            if (op.leg >= n)
                throw std::out_of_range("spinor exceeds external leg count");
            const auto v = column(w.particles[op.leg], op);
            w.spinors[op.dst] = {v.get(0), v.get(1)};
        }
        for (const auto& op : prefixes_) {
            const auto& v = w.spinors[op.src];
            const auto& m = w.matrices[op.mat];
            w.spinors[op.dst] = {mul(v[0], m[0]) + mul(v[1], m[2]), mul(v[0], m[1]) + mul(v[1], m[3])};
        }
        for (std::size_t i = 0; i < chains_.size(); ++i) {
            const auto& op = chains_[i];
            for (unsigned l = 0; l <= op.lm; ++l) {
                const auto& x = w.spinors[op.bra + l];
                for (unsigned r = 0; r <= op.rm; ++r) {
                    const auto& y = w.spinors[op.ket + r];
                    const auto z = mul(x[0], y[0]) + mul(x[1], y[1]);
                    w.chains[i][2 * l + r] = op.minus ? -z : z;
                }
            }
        }
        for (std::size_t i = 0; i < traces_.size(); ++i) {
            const auto& word = traces_[i];
            if (word.empty()) {
                w.traces[i] = 2;
                continue;
            }
            auto x = w.matrices[word.front()];
            for (std::size_t j = 1; j < word.size(); ++j) {
                const auto& m = w.matrices[word[j]];
                x = {mul(x[0], m[0]) + mul(x[1], m[2]), mul(x[0], m[1]) + mul(x[1], m[3]),
                     mul(x[2], m[0]) + mul(x[3], m[2]), mul(x[2], m[1]) + mul(x[3], m[3])};
            }
            w.traces[i] = x[0] + x[3];
        }
    }

  private:
    struct matrix_op {
        id momentum;
        bool upper;
        template <class Archive> void archive(Archive& a) { a(momentum, upper); }
    };
    struct endpoint_op {
        id dst, leg;
        int spin; // 0 for a massless particle, -1 or +1 otherwise
        bool bra, angle, upper;
        template <class Archive> void archive(Archive& a) { a(dst, leg, spin, bra, angle, upper); }
    };
    struct prefix_op {
        id dst, src, mat;
        template <class Archive> void archive(Archive& a) { a(dst, src, mat); }
    };
    struct chain_op {
        id bra, ket;
        bool lm, rm, minus;
        template <class Archive> void archive(Archive& a) { a(bra, ket, lm, rm, minus); }
    };
    std::vector<std::vector<int>> momenta_;
    std::vector<matrix_op> matrices_;
    std::vector<endpoint_op> endpoints_;
    std::vector<prefix_op> prefixes_;
    std::vector<chain_op> chains_;
    std::vector<std::vector<id>> traces_;

    struct dictionaries {
        std::map<std::vector<int>, id> momenta;
        std::map<std::pair<id, bool>, id> matrices;
        std::map<std::tuple<id, bool, bool, bool, bool>, id> endpoints;
        std::map<std::pair<id, id>, id> prefixes;
        std::map<std::tuple<id, id, bool>, id> chains;
        std::map<std::vector<id>, id> traces;
    };
    std::optional<dictionaries> build_{std::in_place};

    dictionaries& builder() {
        if (!build_)
            throw std::logic_error("kinematic plan is already finished");
        return *build_;
    }
    static id index(std::size_t i) {
        if (i >= std::numeric_limits<id>::max())
            throw std::length_error("kinematic plan too large");
        return static_cast<id>(i);
    }
    id next_slot() const { return index(endpoints_.size() + prefixes_.size()); }

    id matrix(id momentum, bool upper) {
        if (momentum >= momenta_.size())
            throw std::out_of_range("unknown insertion momentum");
        auto [it, fresh] =
            builder().matrices.try_emplace(std::make_pair(momentum, upper), index(matrices_.size()));
        if (fresh)
            matrices_.push_back({momentum, upper});
        return it->second;
    }
    id spinor(endpoint e, bool bra) {
        if (!e.massive)
            e.upper = true;
        const auto key = std::make_tuple(index(e.leg), bra, e.angle, e.upper, e.massive);
        auto [it, fresh] = builder().endpoints.try_emplace(key, next_slot());
        if (fresh) {
            for (int s = 0; s <= e.massive; ++s) {
                const int spin = e.massive ? 2 * s - 1 : 0;
                endpoints_.push_back({next_slot(), index(e.leg), spin, bra, e.angle, e.upper});
            }
        }
        return it->second;
    }
    static spinas::cvector column(spinas::particle& p, const endpoint_op& op) {
        const int s = op.spin;
        if (op.bra) {
            if (op.angle)
                return s ? p.langle(s, op.upper) : p.langle();
            return s ? p.lsquare(s, op.upper) : p.lsquare();
        }
        if (op.angle)
            return s ? p.rangle(s, op.upper) : p.rangle();
        return s ? p.rsquare(s, op.upper) : p.rsquare();
    }
    static cdouble mul(const cdouble& x, const cdouble& y) {
        return {x.real() * y.real() - x.imag() * y.imag(), x.real() * y.imag() + x.imag() * y.real()};
    }

    // Validate archived addresses once, outside the phase-space loop.
    void check_indices() const {
        const auto require = [](bool ok) {
            if (!ok)
                throw std::invalid_argument("invalid archived kinematic instruction");
        };
        for (const auto& sum : momenta_)
            for (int label : sum)
                require(label != 0 && label != std::numeric_limits<int>::min());
        for (const auto& m : matrices_)
            require(m.momentum < momenta_.size());
        std::vector<bool> defined(endpoints_.size() + prefixes_.size());
        for (const auto& e : endpoints_) {
            require(e.dst < defined.size() && !defined[e.dst] && e.spin >= -1 && e.spin <= 1);
            defined[e.dst] = true;
        }
        for (const auto& s : prefixes_) {
            require(s.src < s.dst && s.dst < defined.size() && defined[s.src] && !defined[s.dst] &&
                    s.mat < matrices_.size());
            defined[s.dst] = true;
        }
        for (const auto& c : chains_)
            require(std::size_t(c.bra) + c.lm < defined.size() && std::size_t(c.ket) + c.rm < defined.size());
        for (const auto& word : traces_) {
            require(word.size() % 2 == 0);
            for (id m : word)
                require(m < matrices_.size());
        }
    }
};

} // namespace hepcat::graph_detail
