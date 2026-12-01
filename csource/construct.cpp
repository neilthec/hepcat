#include "amplitude.hpp"
#include "generation_plan.hpp"
#include "reduce.hpp"
#include "validation_inventory.hpp"
#include "residue.hpp"
#include "ordered_residues.hpp"

#include <algorithm>
#include <chrono>
#include <sstream>

namespace hepcat {
namespace {
std::string validation_failure(const validation_report &report) {
  std::ostringstream reason;
  reason << "construction validation failed (seed " << report.seed << ")";
  for (const auto &row : report.checks)
    if (row.status != check_outcome::pass)
      reason << "\n" << row.kind << " " << row.label << ": " << row.detail;
  for (const auto &row : report.numerical)
    if (row.status != check_outcome::pass) {
      reason << "\n"
             << row.kind << ": " << row.failures << " mismatches in "
             << row.compared << "/" << report.requested << " points";
      if (!row.detail.empty())
        reason << ", " << row.detail;
    }
  return reason.str();
}
} // namespace

construction_validation_error::construction_validation_error(
    validation_report checks)
    : std::runtime_error(validation_failure(checks)),
      report(std::move(checks)) {}

const construction_report &amplitude::last_construction() const {
  if (!construction_)
    throw std::logic_error("no successful construction for this amplitude");
  return *construction_;
}

const amp_expression &amplitude::construct(const construct_options &options) {
  using clock = std::chrono::steady_clock;
  const auto start = clock::now();
  if (vertices_model_ && vertices_model_->is_feynman())
    throw std::invalid_argument("Construction requires a constructive vertex model. Supply a Feynman model for validation.");
  amplitude staged = *this;
  construction_report report;
  auto run = [&](const char *name, auto action) {
    if (options.progress)
      options.progress(name);
    auto before = clock::now();
    action();
    report.seconds.emplace_back(
        name, std::chrono::duration<double>(clock::now() - before).count());
  };
  auto policy = options.pole_preference.value_or(
      references_ == generation_references::automatic
          ? generation_references::physical
          : references_);
  auto select_references = [&](generation_references choice) {
    if (!staged.vertices_model_ || choice == staged.references_) return;
    auto remove_generated = [](auto &rows) {
      rows.erase(std::remove_if(rows.begin(), rows.end(),
                                [](const auto &row) { return row.generated_; }),
                 rows.end());
    };
    staged.references_ = choice;
    remove_generated(staged.diagrams_);
    remove_generated(staged.products_);
    staged.diagrams_generated_ = staged.channels_generated_ = false;
  };
  select_references(policy);
  auto factor = options.factorization;
  if (!factor.workers)
    factor.workers = options.workers;

  auto validate_and_publish = [&]() -> const amp_expression& {
    auto validation = options.validation;
    if (!validation.workers)
      validation.workers = options.workers;
    run("Validate", [&] {
      if (staged.feynman_model_) staged.generate_feynman_diagrams(options.workers);
      report.validation =
          options.reference_amplitude
              ? staged.validate_against(*options.reference_amplitude, validation)
              : staged.validate(validation);
      if (!report.validation.passed())
        throw construction_validation_error(std::move(report.validation));
    });
    report.total_seconds =
        std::chrono::duration<double>(clock::now() - start).count();
    staged.construction_ = std::move(report);
    *this = std::move(staged);
    return final_amplitude();
  };

  if (options.ordered_transverse_reconstruction) {
    if (!staged.vertices_model_ || !staged.channels_model_ || policy != generation_references::physical)
      throw std::invalid_argument("Ordered transverse reconstruction requires constructive models and physical poles");
    if (!factor.correction_basis.empty() || !options.high_energy.correction_basis.empty() ||
        !options.high_energy.parameter_points.empty() || !options.symmetry_candidates.empty())
      throw std::invalid_argument("Ordered reconstruction uses only the model's lower-point amplitudes and parameters");
    run("Generate lower-point factorization products", [&] { staged.generate_factorization_products(options.workers); });
    run("Reconstruct and simplify ordered residues", [&] {
      Algebra a;
      std::vector<Id> masses;
      for (const auto &mass : masses_) masses.push_back(a.parse(mass));
      a.setKinematics(masses,{});
      staged.report_ = {};
      auto result = ordered_residue_reconstruction(a,staged,*staged.vertices_model_,staged.report_);
      staged.completed_.emplace(a,result.retained_sum,masses_);
      staged.before_final_reduction_ = staged.completed_;
      staged.high_energy_result_.emplace(a,result.reduced,masses_);
      staged.report_.route = "OrderedTransverseResidues";
      staged.high_energy_report_ = {};
      staged.high_energy_report_.bound = options.high_energy.energy_bound.value_or(4 - static_cast<int>(masses_.size()));
      staged.high_energy_report_.route = "OrderedTransverseBoundary";
      staged.high_energy_report_.nodes_before_final_reduction = staged.completed_->leaf_count();
      staged.high_energy_report_.nodes_after_final_reduction = staged.high_energy_result_->leaf_count();
    });
    return validate_and_publish();
  }

  bool symmetry_completed = false;
  if (!options.symmetry_candidates.empty() && staged.vertices_model_ && staged.channels_model_) {
    run("Check constructive symmetry partners", [&] {
      staged.generate_factorization_products(options.workers);
      std::vector<int> colors;
      for (const auto& leg : staged.particles_) {
        const auto& particle = staged.vertices_model_->particle(leg);
        colors.push_back(particle.color == 3 && leg == particle.antiname ? -3 : particle.color);
      }
      Algebra tree;
      std::vector<Id> expected;
      for (const auto& mass : staged.masses_) expected.push_back(tree.parse(mass));
      tree.setKinematics(expected, {});
      const auto bound = options.high_energy.energy_bound.value_or(4 - int(expected.size()));
      for (const auto& candidate : options.symmetry_candidates) {
        if (candidate.import_masses(tree) != expected) continue;
        const auto root = candidate.import_into(tree);
        auto settings = options.high_energy;
        if (settings.parameter_points.empty())
          staged.bind_model_parameters(tree, root, settings, true, 71);
        // Fix any overall charge or crossing normalization on a target-model
        // cut, then test the result on independently sampled signed residues.
        std::optional<mpq_class> scale;
        try {
          scale = validation_detail::residue_normalization(tree, staged, candidate,
                      settings.parameter_points, colors);
        } catch (const residue_unsupported&) {
          continue;
        }
        if (!scale) continue;
        amp_expression image(tree, tree.mul({tree.exact(*scale), root}), staged.masses_);
        const auto checks = native_builtin_checks(staged, image, bound,
            settings.parameter_points, 4, 1, 76121, colors, factor.workers);
        if (checks.empty() || !std::all_of(checks.begin(), checks.end(),
              [](const auto& row) { return row.status == check_outcome::pass; })) continue;
        staged.completed_ = std::move(image);
        staged.report_ = {};
        staged.report_.route = "ConstructiveSymmetry";
        staged.report_.channels = std::count_if(checks.begin(), checks.end(),
            [](const auto& row) { return row.kind == "Physical"; });
        symmetry_completed = true;
        return;
      }
    });
  }
  if (!symmetry_completed) run("Generate and reduce", [&] {
    if (staged.vertices_model_) {
      staged.generate_diagrams(options.workers);
      if (staged.channels_model_) staged.generate_factorization_products(options.workers);
    }
    staged.reduce(options.workers);
  });
  if (!symmetry_completed) run("Complete factorization", [&] {
    // With only massless external states, a local polynomial in their spinors
    // has nonnegative fixed-angle energy degree. If every lower-point product
    // vanishes, locality and a negative growth bound therefore force zero.
    // A user-supplied row, a contact vertex, or a different bound retains the
    // ordinary completion path. The final validation still checks every cut.
    const auto bound = options.high_energy.energy_bound.value_or(4 - int(masses_.size()));
    if (vertices_model_ && channels_model_ && staged.channels_generated_ &&
        staged.products_.empty() && masses_.size() > 4 && bound < 0 &&
        std::all_of(masses_.begin(), masses_.end(), [](const auto &m) { return m == "0"; }) &&
        std::all_of(staged.diagrams_.begin(), staged.diagrams_.end(),
                    [](const auto &d) { return d.generated_ && !d.shells.empty(); }) &&
        factor.correction_basis.empty() && options.high_energy.correction_basis.empty()) {
      staged.completed_.emplace("0", masses_);
      staged.report_ = {};
      staged.report_.route = "VanishingResiduesAndLocality";
    } else {
      staged.complete_factorization(factor);
    }
  });
  auto energy = options.high_energy;
  if (!energy.workers)
    energy.workers = options.workers;
  run("Complete high energy and reduce",
      [&] {
        try {
          staged.complete_high_energy(energy);
        } catch (const std::runtime_error&) {
          if (!staged.vertices_model_ || !staged.channels_model_ ||
              policy != generation_references::cyclic)
            throw;
          // Try a different constructive continuation only after the intrinsic
          // energy test fails. The comparison model is read in the next stage.
          select_references(generation_references::physical);
          staged.generate_diagrams(options.workers);
          staged.generate_factorization_products(options.workers);
          staged.reduce(options.workers);
          staged.complete_factorization(factor);
          staged.complete_high_energy(energy);
        }
      });
  return validate_and_publish();
}
} // namespace hepcat
