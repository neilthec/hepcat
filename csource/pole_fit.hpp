#pragma once
#include "validation_inventory.hpp"
#include "residue.hpp"
#include <functional>
#include <iterator>
#include <set>

namespace hepcat::pole_fit {
using ids = std::vector<Id>;
using bindings = std::map<Id, mpq_class>;
using cut = validation_detail::channel_obligation;

ids local_scalar_weights(Algebra&, Id seed, Id target, const std::set<Id>& masses, Id mass_unit);

struct tensor {
    Id expression;
    int insertions;
};
using samples = std::vector<bindings>;

// Each model assignment gives one equation for the scalar coefficients of
// every independent spin tensor. Generate more assignments only when a
// candidate needs them and share the same assignments between the cuts.
class parameter_grid {
    std::function<samples(unsigned)> generate;
    samples cache;

  public:
    explicit parameter_grid(std::function<samples(unsigned)> sampler) : generate(std::move(sampler)) {}
    const bindings &operator[](std::size_t i) {
        while (cache.size() <= i) {
            auto next = generate(static_cast<unsigned>(cache.size() + 1));
            if (next.empty())
                throw residue_unsupported("no exact model parameter assignments");
            cache.insert(cache.end(), std::make_move_iterator(next.begin()),
                         std::make_move_iterator(next.end()));
        }
        return cache[i];
    }
};

// Homogeneous massive spinor chains and momentum contractions. The optional
// budget bounds ansatz growth without changing the ordinary completion path.
std::vector<tensor> spin_tensors(Algebra &, const std::vector<int> &spins, int degree,
                                 const std::vector<int> &chirality, const std::vector<int> &order,
                                 int spectator = 0, bool mixed_vector_indices = false,
                                 std::size_t max_terms = 0, bool opposite_null_references = false);
samples model_points(Algebra &, const model &, const ids &, const std::vector<unsigned> &,
                     bool probe_each_input = false);
bool agrees(Algebra &, const cut &, Id candidate, const samples &, unsigned first_chart,
            factorization_report &);
// Dimensionless model factors carried by the current signed residue deficit.
ids ordered_polarization_couplings(Algebra&, const cut&, Id seed, const std::set<Id>& masses,
                                  Id mass_unit, const bindings&);
std::optional<Id> pole_correction(Algebra &, const cut &, Id partial_sum, const std::vector<tensor> &,
                                  const std::set<Id> &masses, Id mass_unit, int spinor_pairs, parameter_grid &,
                                  const samples &controls, bool mass_ratios, bool odd_mass_powers,
                                  factorization_report &);
} // namespace hepcat::pole_fit
