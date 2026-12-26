#pragma once
#include "amp_expression.hpp"
#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace hepcat {
// Order equivalent validated representations. A physical form may have up to
// twice the complexity. Equal pole content is ordered by complexity, then leaves.
struct amplitude_form_size {
    std::size_t complexity;
    std::size_t leaves;
    bool physical;

    bool preferred_to(const amplitude_form_size& other) const {
        if (physical == other.physical)
            return std::make_pair(complexity, leaves) < std::make_pair(other.complexity, other.leaves);
        const auto physical_score = physical ? complexity : other.complexity;
        const auto mixed_score = physical ? other.complexity : complexity;
        const bool choose_physical = physical_score / 2 + physical_score % 2 <= mixed_score;
        return physical == choose_physical;
    }
};

class Algebra;
class model;
struct sewing_model;
struct sewing_cache;
struct model_particle {
    std::string description, name, antiname;
    int pdg = 0, spin2 = 0;
    std::string mass, width;
    int color = 1;
    std::string auxiliary, latex, anti_latex;
};
struct model_vertex {
    std::vector<std::string> legs;
    std::uint32_t factor, expression; // Node IDs in model::algebra().
    bool pending_constructive_derivation = false;
    bool sewing_input = false; // explicitly selected complete four-point amplitude
};
struct model_parameter {
    std::string name;
    std::uint32_t symbol, definition;
    std::string comment;
};

// Copies share an immutable table and interned expression arena.
class model {
  public:
    model(const std::filesystem::path& directory, unsigned number, std::string parameter_scope = {});
    // Read complete rows up to this multiplicity, retaining the full model parameter scope.
    model(const std::filesystem::path& directory, unsigned number, std::string parameter_scope,
          std::size_t maximum_multiplicity);
    static model read(const std::filesystem::path& directory, unsigned number) {
        return model(directory, number);
    }
    const std::vector<model_particle>& particles() const;
    const std::vector<model_vertex>& vertices() const;
    const std::vector<model_parameter>& variables() const;
    const std::vector<model_parameter>& functions() const;
    const model_particle& particle(const std::string& name) const;
    std::string antiparticle(const std::string& name) const;
    // Return the stored factor times expression, with legs numbered in process order.
    // An absent row gives the zero amplitude for these external particles. An ambiguous table or a Feynman model is an error.
    amp_expression retrieve_amplitude(const std::vector<std::string>& process) const;
    // Append a complete lower amplitude in its original external slot order.
    // The returned table shares the source and does not change it.
    model with_factorization_amplitude(const std::vector<std::string>& legs,
                                       const amp_expression& complete) const;
    // Audit the displayed pole locations against the lower amplitudes in this model.
    std::vector<std::string> nonphysical_denominators(const std::vector<std::string>& particles,
                                                     const amp_expression& candidate) const;
    const Algebra& algebra() const;
    const std::string& parameter_scope() const;
    bool requires_physical_poles() const;
    bool prefers_physical_poles() const;
    // Multiplicities declared constructible under the all-line transverse shift.
    bool has_vanishing_transverse_boundary(std::size_t legs) const;
    bool is_feynman() const;
    bool is_sewing_cubic() const;
    bool is_sewing_four_point() const;
    // A catalog may declare zero four-point inputs. Cubics are always implicit.
    bool has_sewing_flags() const;
    model sewing_inputs() const;
    // Request the legacy factorization selection on this view, without
    // changing either the elementary model or a file on disk.
    model without_sewing_flags() const;
    // Immutable elementary-model view. Only the couplings at the listed
    // vertex indices change, never particle masses or parameter definitions.
    model scaled_vertices(const std::vector<std::pair<std::size_t,double>>&) const;
    std::shared_ptr<const sewing_model> matched_sewing_inputs(const model* elementary = nullptr) const;
    // Bind only active model-scoped atoms and their dependencies. A foreign
    // scope belongs to another model and is omitted from the returned points.
    using parameter_points = std::vector<std::vector<std::pair<std::string, std::string>>>;
    parameter_points high_energy_parameter_points(const std::vector<std::string>& active_parameters) const;
    // The second overload selects three consecutive deterministic model assignments.
    parameter_points high_energy_parameter_points(const std::vector<std::string>& active_parameters,
                                                  unsigned first_variant) const;

    // A common base and one exact perturbation of each active independent input.
    // Re-evaluate all dependent model functions after each perturbation.
    parameter_points parameter_probes(const std::vector<std::string>& active_parameters, unsigned variant) const;

  private:
    friend class amplitude;
    std::shared_ptr<const sewing_model> elementary_sewing_inputs() const;
    friend model add_local_remainder(const model&, const std::vector<std::string>&, const amp_expression&);
    friend sewing_model make_sewing_model(const model&);
    friend sewing_model make_sewing_model(const model&, const model&);
    friend model sewing_validation_model(const sewing_model&, const model*);
    bool same_catalog(const model&) const;
    model cubic_inputs(const model& four_point) const;
    friend std::size_t update_sewing_flags(const std::filesystem::path&, unsigned, unsigned);
    struct data;
    explicit model(std::shared_ptr<const data> contents) : data_(std::move(contents)) {}
    std::shared_ptr<const data> data_;
    std::shared_ptr<sewing_cache> sewing_cache_;
};
// Discover the independent local interactions and replace only the sewing
// declarations in the catalog header. Returns the number of four-point inputs.
std::size_t update_sewing_flags(const std::filesystem::path& directory, unsigned elementary_number,
                                unsigned catalog_number);
std::uint32_t contract_model_couplings(Algebra&, std::uint32_t root, const model&);
} // namespace hepcat
