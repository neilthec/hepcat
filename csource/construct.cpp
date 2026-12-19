#include "amplitude.hpp"
#include "bose_contour.hpp"
#include "equal_helicity_line.hpp"
#include "local_completion.hpp"
#include "generation_plan.hpp"
#include "sewing_blocks.hpp"
#include "sewing_model.hpp"
#include "reduce.hpp"
#include "validation_inventory.hpp"
#include "residue.hpp"
#include "ordered_residues.hpp"
#include "model_expression.hpp"
#include "massive_pole_numerators.hpp"

#include <set>

#include <algorithm>
#include <chrono>
#include <iostream>
#include <sstream>

namespace hepcat {
namespace {
using method = reconstruction_method;

struct routing_decision {
  method first;
  const char* reason;
};

// Spin content is cheap to inspect before generating any diagrams or cuts.
// Restrict the radiation heuristic to multiplicities with validated candidates.
routing_decision first_method(const model& vertices, const std::vector<std::string>& legs,
                              generation_references references, bool prefer_physical) {
  if (legs.size() < 5 || legs.size() > 7)
    return {method::ordinary, "no routing measurements at this multiplicity"};
  bool colorless = true;
  unsigned fermions = 0, chiral = 0, massive_vectors = 0, null_vectors = 0;
  std::set<std::string> fermion_species;
  for (const auto& leg : legs) {
    const auto& p = vertices.particle(leg);
    colorless = colorless && p.color == 1;
    if (p.spin2 == 1) {
      ++fermions;
      fermion_species.insert(std::min(p.name, p.antiname));
      if (p.mass == "0") ++chiral;
    } else if (p.spin2 == 2) {
      if (p.mass == "0") ++null_vectors;
      else ++massive_vectors;
    }
  }
  // A common reference for several radiation legs can expose physical
  // denominators before ordinary completion expands the fermion lines.
  const bool fermion_radiation = colorless && fermions >= 2 && fermions % 2 == 0 &&
      !chiral && fermions + null_vectors == legs.size();
  if (fermion_radiation && null_vectors >= 2) {
    if (references == generation_references::physical)
      return {method::ordered, "multiple massless vectors radiated by massive color-singlet fermions, physical references"};
    if (legs.size() == 6 && fermions >= 4)
      return {method::ordered, "multiple fermion lines with massless radiation, measured with cyclic references"};
  }
  if (references == generation_references::cyclic)
    return {method::ordinary, "ordinary first for these cyclic-reference inputs"};
  if (legs.size() != 5)
    return {method::ordinary, "no measured ordered advantage for this spin content"};
  if (fermion_radiation && null_vectors == 1)
    return {method::ordinary, "single massless vector radiated by two color-singlet fermion pairs"};
  if (!null_vectors && massive_vectors >= 3)
    return {method::ordered, "three or more massive vector polarizations"};
  if (massive_vectors && chiral && chiral < fermions)
    return {method::ordered, "massive vector with chiral and massive fermions"};
  // For two distinct fermion species ordinary completion usually handles
  // the repeated pair structures cheaply. Check its pole content afterwards.
  if (fermions == 4 && chiral < fermions && fermion_species.size() != 2 &&
      (massive_vectors || (prefer_physical && null_vectors)))
    return {method::ordered, "two fermion pairs coupled to a vector"};
  if (!fermions && massive_vectors >= 2 && massive_vectors + null_vectors < legs.size() && null_vectors <= 1)
    return {method::ordered, "massive vectors and scalars with at most one massless vector"};
  return {method::ordinary, "ordinary completion favored for this external spin content"};
}

// Try normalized vector wavefunctions early when the same null leg radiates
// from massive vector and (if present) fermion lines. Their cuts then share
// polarization-normalization poles. At five points a single compatible partner
// suffices for a tree denominator, and at most two null legs keep the basis small.
bool prefer_polarized_residues(Algebra& a, const amplitude& process, const model& vertices) {
  const auto& legs = process.particles();
  if (legs.size() != 5) return false;
  std::vector<int> null_vectors, massive_vectors, fermions;
  for (std::size_t i = 0; i < legs.size(); ++i) {
    const int spin = vertices.particle(legs[i]).spin2;
    const bool massless = a.masses()[i] == a.integer(0);
    if (spin == 2) (massless ? null_vectors : massive_vectors).push_back(static_cast<int>(i + 1));
    else if (spin == 1 && !massless) fermions.push_back(static_cast<int>(i + 1));
    else return false;
  }
  if (null_vectors.empty() || null_vectors.size() > 2 || massive_vectors.size() < 2 ||
      (!fermions.empty() && fermions.size() != 2)) return false;
  auto radiates = [&](int k, const std::vector<int>& emitters) {
    for (int emitter : emitters) {
      for (const auto& row : process.factorization_products()) {
        for (const auto& shell : row.shells) {
          auto contains = [&](int leg) {
            return std::find(shell.legs.begin(), shell.legs.end(), leg) != shell.legs.end();
          };
          const bool pair = shell.legs.size() == 2 && contains(k) && contains(emitter);
          const bool complement = shell.legs.size() == legs.size() - 2 && !contains(k) && !contains(emitter);
          if ((pair || complement) && a.parse(shell.mass) == a.masses()[emitter - 1]) return true;
        }
      }
    }
    return false;
  };
  return std::all_of(null_vectors.begin(), null_vectors.end(), [&](int k) {
    return radiates(k, massive_vectors) && (fermions.empty() || radiates(k, fermions));
  });
}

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

// The cut numerator and its reference momenta are chosen when the lower-point
// products are generated. Reordering the cuts alone cannot change that basis.
void amplitude::reconstruct_ordered(const construct_options& options, int bound, bool physical_only) {
  Algebra a;
  std::vector<Id> masses;
  for (const auto& mass : masses_) masses.push_back(a.parse(mass));
  a.setKinematics(masses, {});
  auto store = [&](const ordered_result& result) {
    completed_.emplace(a, result.retained_sum, masses_);
    before_final_reduction_ = completed_;
    high_energy_result_.emplace(a, result.reduced, masses_);
  };
  const bool prefer_physical = vertices_model_->prefers_physical_poles() || channels_model_->prefers_physical_poles();
  auto fit_polarizations = [&] {
    factorization_report attempt;
    auto result = ordered_residue_reconstruction(a, *this, *vertices_model_, attempt,
        ordered_search::polarizations, physical_only, prefer_physical);
    store(result);
    report_ = std::move(attempt);
  };
  const bool polarized_first = prefer_polarized_residues(a, *this, *vertices_model_);
  if (polarized_first) {
    try {
      fit_polarizations();
      return;
    } catch (const residue_unsupported&) {
      // Other tensor bases and regenerated lower products remain available.
    }
  }
  report_ = {};
  try {
    const auto search = references_ == generation_references::cyclic
        ? ordered_search::cyclic_presentation : ordered_search::usual;
    store(ordered_residue_reconstruction(a, *this, *vertices_model_, report_, search, physical_only, prefer_physical));
    return;
  } catch (const ordered_basis_exhausted& original) {
    // Explicitly supplied products may carry extra assumptions. Only regenerate
    // model-derived residues. A change of labels cannot repair missing physics.
    const bool generated = std::all_of(products_.begin(), products_.end(), [](const auto& r) { return r.generated_; });
    std::vector<int> colors;
    std::vector<std::size_t> pivots;
    for (std::size_t i = 0; i < particles_.size(); ++i) {
      const auto& leg = particles_[i];
      const auto& p = vertices_model_->particle(leg);
      colors.push_back(p.color == 3 && leg == p.antiname ? -3 : p.color);
      if (p.spin2 == 2 && masses[i] == a.integer(0)) pivots.push_back(i);
    }
    std::set<std::vector<std::string>> seen{particles_};
    for (auto pivot : pivots) {
      if (!generated) break;
      for (int direction : {1, -1}) {
        std::vector<std::string> legs;
        std::vector<Id> labels;
        const int n = static_cast<int>(particles_.size());
        for (int j = 0; j < n; ++j) {
          const int old = (static_cast<int>(pivot) + direction*j + n) % n;
          legs.push_back(particles_[old]);
          labels.push_back(a.integer(old + 1));
        }
        if (!seen.insert(legs).second) continue;
        amplitude alternate(legs, *vertices_model_, *channels_model_, references_);
        alternate.generate_factorization_products(options.workers);
        Algebra trial;
        std::vector<Id> trial_masses;
        for (const auto& mass : alternate.masses_) trial_masses.push_back(trial.parse(mass));
        trial.setKinematics(trial_masses, {});
        factorization_report attempt;
        try {
          const auto fit = ordered_residue_reconstruction(trial, alternate, *vertices_model_, attempt, ordered_search::primary, physical_only, prefer_physical);
          auto restore = [&](Id id) {
            amp_expression image(trial, id, alternate.masses_);
            return model_detail::relabel_external(a, image.import_into(a), labels);
          };
          const Id candidate = restore(fit.reduced);
          amp_expression image(a, candidate, masses_);
          high_energy_options parameters;
          bind_model_parameters(a, candidate, parameters, true, 71);
          const auto scale = validation_detail::residue_normalization(a, *this, image,
                                                parameters.parameter_points, colors);
          if (!scale || (*scale != 1 && *scale != -1)) continue;
          const Id sign = a.exact(*scale);
          const Id reduced = a.mul({sign, candidate});
          amp_expression signed_image(a, reduced, masses_);
          // Include the original signed residues and zero residues on any
          // additional apparent poles introduced by the change of reference.
          const auto checks = native_builtin_checks(*this, signed_image, bound,
              parameters.parameter_points, 4, 1, 76121, colors, options.workers);
          if (checks.empty() || !std::all_of(checks.begin(), checks.end(),
                 [](const auto& row) { return row.status == check_outcome::pass; })) continue;
          store({a.mul({sign, restore(fit.retained_sum)}), reduced});
          report_ = std::move(attempt);
          return;
        } catch (const residue_unsupported&) {
          continue;
        }
      }
    }
    if (!polarized_first && particles_.size() == 5 && !pivots.empty()) {
      try {
        fit_polarizations();
        return;
      } catch (const residue_unsupported& e) {
        throw ordered_basis_exhausted(std::string(original.what()) + "; " + e.what());
      }
    }
    if (seen.size() == 1) throw;
    throw ordered_basis_exhausted(std::string(original.what()) + "; " + std::to_string(seen.size()-1) +
                                 " alternate external orderings exhausted");
  }
}

const amp_expression &amplitude::construct(const construct_options &options) {
  using clock = std::chrono::steady_clock;
  const auto start = clock::now();
  if (vertices_model_ && vertices_model_->is_feynman())
    throw std::invalid_argument("Construction requires a constructive vertex model. Supply a Feynman model for validation.");
  if (!sewing_model_ && vertices_model_ &&
      (vertices_model_->is_sewing_cubic() || vertices_model_->is_sewing_four_point()))
    throw std::invalid_argument("Construction requires both files of the sewing model");
  amplitude staged = *this;
  staged.direct_sewn_ = false;
  // In a four-point diagram calculation both sides of every cut are
  // cubic, so a generated pair already contains the complete targets.
  if (vertices_model_ && !staged.channels_model_ && particles_.size() == 4 &&
      (options.method == method::diagrams || options.method == method::ordered ||
       options.ordered_transverse_reconstruction))
    staged.attach_channels(sewing_model_ ? sewing_validation_model(*sewing_model_) : *vertices_model_);
  construction_report report;
  auto run = [&](const char *name, auto action) {
    if (options.progress)
      options.progress(name);
    auto before = clock::now();
    try {
      action();
    } catch (const reconstruction_unresolved&) {
      report.seconds.emplace_back(name, std::chrono::duration<double>(clock::now() - before).count());
      throw;
    }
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
  const bool physical_only = options.require_physical_poles ||
      (staged.channels_model_ && staged.channels_model_->requires_physical_poles()) ||
      (staged.vertices_model_ && staged.vertices_model_->requires_physical_poles());
  const bool prefer_physical = policy == generation_references::physical &&
      ((staged.channels_model_ && staged.channels_model_->prefers_physical_poles()) ||
       (staged.vertices_model_ && staged.vertices_model_->prefers_physical_poles()));
  select_references(policy);
  auto factor = options.factorization;
  if (!factor.workers)
    factor.workers = options.workers;

  auto check_poles = [&](const amp_expression* proposal = nullptr) -> std::string {
    if ((!physical_only && !prefer_physical) || staged.masses_.size() < 4) return {};
    const auto& final = proposal ? *proposal : staged.final_amplitude();
    Algebra a;
    a.setKinematics(final.import_masses(a), {});
    std::vector<numerator_shell> allowed;
    for (const auto& product : staged.products_)
      allowed.insert(allowed.end(), product.shells.begin(), product.shells.end());
    const auto bad = validation_detail::nonphysical_factors(a, final.import_into(a), allowed);
    return bad.empty() ? std::string() : a.format(bad.front());
  };
  auto validate_and_publish = [&]() -> const amp_expression& {
    auto validation = options.validation;
    if (!validation.energy_bound) validation.energy_bound = options.high_energy.energy_bound;
    if (!validation.workers)
      validation.workers = options.workers;
    run("Validate", [&] {
      if (staged.feynman_model_) staged.generate_feynman_diagrams(options.workers);
      report.validation =
          options.reference_amplitude
              ? staged.validate_against(*options.reference_amplitude, validation)
              : staged.validate(validation);
      if (staged.direct_sewn_ && !report.validation.skipped_residues.empty()) {
        const auto count = report.validation.skipped_residues.size();
        const auto note = "Skipped " + std::to_string(count) +
            (count == 1 ? " physical residue check" : " physical residue checks") +
            " because lower amplitudes are unavailable. See skipped_residues.";
        if (options.progress) options.progress(note);
        else std::clog << "HEPCAT: " << note << '\n';
      }
      if (!(staged.direct_sewn_ ? report.validation.passed_available() : report.validation.passed()))
        throw construction_validation_error(std::move(report.validation));
    });
    report.total_seconds =
        std::chrono::duration<double>(clock::now() - start).count();
    staged.construction_ = std::move(report);
    // Keep the supplied elementary model intact for a subsequent explicit
    // diagram run on the same process.
    if (staged.direct_sewn_) staged.vertices_model_ = vertices_model_;
    *this = std::move(staged);
    return final_amplitude();
  };

  auto reconstruct_from_cuts = [&](bool strict) {
    run("Reconstruct and simplify ordered residues", [&] {
      const auto bound = options.high_energy.energy_bound.value_or(4 - static_cast<int>(masses_.size()));
      staged.reconstruct_ordered(options, bound, strict);
      staged.report_.route = "OrderedTransverseResidues";
      staged.high_energy_report_ = {};
      staged.high_energy_report_.bound = options.high_energy.energy_bound.value_or(4 - static_cast<int>(masses_.size()));
      staged.high_energy_report_.route = "OrderedTransverseBoundary";
      staged.high_energy_report_.nodes_before_final_reduction = staged.completed_->leaf_count();
      staged.high_energy_report_.nodes_after_final_reduction = staged.high_energy_result_->leaf_count();
    });
  };
  const bool model_inputs = staged.vertices_model_ && staged.channels_model_ &&
      policy == generation_references::physical;
  const bool custom_inputs = !factor.correction_basis.empty() || !options.high_energy.correction_basis.empty() ||
      !options.high_energy.parameter_points.empty() || !options.symmetry_candidates.empty();
  auto requested = options.method;
  if (options.ordered_transverse_reconstruction) {
    if (requested != method::automatic && requested != method::ordered)
      throw std::invalid_argument("Conflicting forced reconstruction methods");
    requested = method::ordered;
  }
  const bool cyclic_ordered_inputs = staged.vertices_model_ && staged.channels_model_ &&
      policy == generation_references::cyclic && staged.particles_.size() >= 5;
  if (requested == method::ordered && ((!model_inputs && !cyclic_ordered_inputs) || custom_inputs))
    throw std::invalid_argument("Ordered reconstruction requires constructive models, physical or cyclic references "
                                "and no external correction bases, parameter points or symmetry candidates");
  auto supplied = [](const auto& rows) {
    return std::any_of(rows.begin(), rows.end(), [](const auto& row) { return !row.generated_; });
  };
  // A certified single charged line can sum its attachments by subsets.
  // This contraction needs only the cubic couplings, never a catalog value.
  auto contract_line = [&](bool physical) {
    Algebra tree;
    std::vector<Id> masses;
    for (const auto& m : masses_) masses.push_back(tree.parse(m));
    tree.setKinematics(masses, {});
    const auto line_start = clock::now();
    auto line = certified_dirac_line(tree, *staged.vertices_model_, particles_, physical);
    if (!line) return false;
    const char* stage = "Sum emissions on a certified Dirac line";
    report.seconds.emplace_back(stage, std::chrono::duration<double>(clock::now() - line_start).count());
    if (options.progress) options.progress(stage);
    if (staged.direct_sewn_) {
      // The certificate checked all orderings on one minimally coupled line.
      report.sewing_elementary_trees = 1;
      for (std::size_t n = 2; n <= particles_.size() - 2; ++n) report.sewing_elementary_trees *= n;
    } else {
      report.first_method = report.final_method = method::ordinary;
      report.selection_reason = "Certified second-order Dirac line";
      run("Generate lower-point factorization products", [&] { staged.generate_factorization_products(options.workers); });
    }
    staged.completed_.emplace(tree, line->expression, staged.masses_);
    if (line->summand)
      staged.completed_->store_bose_summand(tree, *line->summand, std::move(line->vector_legs));
    staged.before_final_reduction_ = staged.completed_;
    if (!line->summand) {
      run("Reduce the contracted spinor current", [&] {
        auto& candidate = *staged.completed_;
        candidate.reduce(policy);
        const auto& input = *staged.before_final_reduction_;
        // An identity can shorten the factored tree while increasing its
        // expanded momentum weight. Keep the better of the two forms.
        const auto weight = [](const amp_expression& e) -> std::optional<std::size_t> {
          try { return e.complexity(); }
          catch (const std::length_error&) { return {}; }
          catch (const std::overflow_error&) { return {}; }
        };
        const auto initial = weight(input), reduced = weight(candidate);
        const bool keep_input = initial && reduced && *initial != *reduced
            ? *initial < *reduced : input.leaf_count() < candidate.leaf_count();
        if (keep_input) candidate = input;
      });
    }
    staged.report_ = {};
    staged.report_.route = line->summand ? "EqualHelicityDiracLine" : "MixedHelicityDiracLine";
    return true;
  };

  // The calibrated inputs are distinct from the catalog used to audit cuts.
  // Freeze the same shared expression used by direct sewing, without a fit
  // to the target residues or an automatic switch to another constructor.
  const bool flagged = staged.vertices_model_ && staged.channels_model_ && staged.channels_model_->has_sewing_flags();
  const bool can_match = policy == generation_references::physical && !custom_inputs &&
      !supplied(staged.diagrams_) && !supplied(staged.products_) && particles_.size() >= 4;
  const bool request_matched = requested == method::automatic || requested == method::sewing;
  if (request_matched && flagged && can_match && !staged.sewing_model_)
    staged.sewing_model_ = staged.channels_model_->matched_sewing_inputs(&*staged.vertices_model_);
  // An explicit cyclic pole preference or custom completion inputs still
  // select their normal routes. A restricted file pair cannot provide those.
  const bool restricted = staged.sewing_model_ && !staged.channels_model_;
  if (request_matched && can_match && !staged.sewing_model_ && staged.vertices_model_ &&
      (!staged.channels_model_ || staged.channels_model_->sewing_cache_)) {
    staged.sewing_model_ = staged.vertices_model_->elementary_sewing_inputs();
    if (!staged.sewing_model_ && !staged.channels_model_)
      throw std::invalid_argument("No supported elementary sewing prescription. Supply complete elementary inputs or a lower-amplitude catalog.");
  }
  if (staged.sewing_model_ && request_matched && (restricted || can_match)) {
    if (policy != generation_references::physical || custom_inputs ||
        supplied(staged.diagrams_) || supplied(staged.products_))
      throw std::invalid_argument("Direct sewing requires physical poles and no manual inputs or completion bases");
    if (particles_.size() < 4)
      throw std::invalid_argument("Direct sewing requires at least four external legs");
    // A local scalar vertex is not a complete four-point amplitude. When
    // the same table is supplied twice, only the cubics can check residues.
    if (staged.channels_model_ && staged.vertices_model_->same_catalog(*staged.channels_model_) &&
        !flagged && !restricted)
      staged.channels_model_ = staged.sewing_model_->four_point;
    staged.vertices_model_ = staged.sewing_model_->blocks.vertices;
    staged.diagrams_.clear();
    staged.products_.clear();
    staged.diagrams_generated_ = staged.channels_generated_ = false;
    staged.direct_sewn_ = true;
    report.first_method = report.final_method = method::sewing;
    report.selection_reason = requested == method::automatic ? "Sew elementary interactions" : "Forced direct sewing";
    const bool cubic_only = staged.sewing_model_->inputs.empty();
    // At low multiplicity also keep the explicit sewing for the signed
    // reduction check. Avoid building a factorial sum for longer lines.
    if (!(cubic_only && particles_.size() >= 6 && contract_line(true))) {
      run("Sew cubic interactions and independent four-point inputs", [&] {
        staged.completed_ = generation::sew_matched_trees(staged.sewing_model_->blocks, particles_,
                                                          report.sewing_elementary_trees);
      });
      staged.before_final_reduction_.reset();
      if (cubic_only && particles_.size() < 6) {
        auto raw = *staged.completed_;
        if (contract_line(true)) {
          if (staged.completed_->complexity() < raw.complexity())
            staged.before_final_reduction_ = std::move(raw);
          else {
            staged.completed_ = std::move(raw);
            staged.before_final_reduction_.reset();
          }
        }
      }
    }
    staged.high_energy_result_ = staged.completed_;
    staged.report_ = {};
    const auto& inputs = staged.sewing_model_->four_point.vertices();
    const bool elementary_only = std::all_of(inputs.begin(),inputs.end(),
        [](const auto& row) { return row.legs.size() == 3; });
    staged.report_.route = elementary_only ? "ElementarySewing" : "FourPointMatchedSewing";
    staged.high_energy_report_ = {};
    staged.high_energy_report_.route = staged.report_.route;
    staged.high_energy_report_.bound = options.high_energy.energy_bound.value_or(4 - int(masses_.size()));
    staged.high_energy_report_.nodes_before_final_reduction = staged.before_final_reduction_
        ? staged.before_final_reduction_->leaf_count() : staged.completed_->leaf_count();
    staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
    run("Check physical denominators", [&] {
      const auto& final = staged.final_amplitude();
      Algebra a;
      a.setKinematics(final.import_masses(a), {});
      const auto allowed = validation_detail::sewing_channel_shells(*staged.vertices_model_, particles_);
      const auto bad = validation_detail::nonphysical_factors(a, final.import_into(a), allowed);
      if (!bad.empty())
        throw reconstruction_unresolved("Direct sewing produced a nonphysical denominator: " + a.format(bad.front()));
    });
    return validate_and_publish();
  }
  if (sewing_model_ && !staged.channels_model_)
    throw std::invalid_argument("Diagram and ordered construction require a separate lower-point catalog");
  // Ordered reconstruction does not consume hand-entered diagrams. Explicit
  // residue products, however, are valid input to a forced ordered run.
  if (requested == method::ordered && supplied(staged.diagrams_))
    throw std::invalid_argument("Ordered reconstruction cannot use manually supplied diagrams");
  const bool eligible = requested == method::automatic && (model_inputs || cyclic_ordered_inputs) && !custom_inputs &&
      staged.vertices_model_->has_vanishing_transverse_boundary(particles_.size()) &&
      !options.high_energy.energy_bound.has_value() && !supplied(staged.diagrams_) && !supplied(staged.products_) &&
      std::all_of(particles_.begin(), particles_.end(), [&](const auto& leg) {
        const int spin = staged.vertices_model_->particle(leg).spin2;
        return spin >= 0 && spin <= 2;
      }) && std::none_of(staged.vertices_model_->vertices().begin(), staged.vertices_model_->vertices().end(),
        [&](const auto& v) {
          return v.legs.size() == particles_.size() &&
                 std::is_permutation(v.legs.begin(), v.legs.end(), particles_.begin());
        });
  const auto decision = requested != method::automatic ? routing_decision{requested, "forced by caller"} :
      eligible ? first_method(*staged.vertices_model_, particles_, policy, physical_only || prefer_physical) :
                   routing_decision{method::ordinary, "ordinary construction for the supplied model, multiplicity or inputs"};
  // Only extend cyclic automatic selection to sectors with paired evidence.
  const bool can_switch = eligible && (model_inputs || decision.first == method::ordered);
  report.first_method = decision.first;
  report.selection_reason = decision.reason;

  if (requested == method::automatic && (model_inputs || cyclic_ordered_inputs) &&
      !custom_inputs && !options.high_energy.energy_bound && !supplied(staged.diagrams_) &&
      !supplied(staged.products_) && particles_.size() >= 6 && particles_.size() <= 9) {
    const bool physical = physical_only || policy == generation_references::physical;
    if (contract_line(physical)) {
      staged.high_energy_result_ = staged.completed_;
      staged.report_.channels = staged.products_.size();
      staged.high_energy_report_ = {};
      staged.high_energy_report_.bound = 4 - static_cast<int>(masses_.size());
      staged.high_energy_report_.route = staged.report_.route;
      staged.high_energy_report_.nodes_before_final_reduction = staged.before_final_reduction_->leaf_count();
      staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
      if (physical && !check_poles().empty()) throw residue_unsupported("Nonphysical denominator in Dirac line");
      return validate_and_publish();
    }
  }

  const bool sewing_inputs = staged.vertices_model_ && staged.channels_model_ && !custom_inputs &&
      !supplied(staged.diagrams_) && !supplied(staged.products_) && particles_.size() >= 4;
  if (requested == method::sewing && !sewing_inputs)
    throw std::invalid_argument("Model sewing requires constructive vertex and lower-amplitude models "
                                "and no manually supplied rows or correction bases");

  // With no model residues, a local tree amplitude of massless states is
  // a polynomial of nonnegative energy degree. A negative fixed-angle bound
  // forces that polynomial to vanish. Check declared contacts even when this
  // route has not generated elementary trees. No numerical zero is inferred.
  auto construct_pole_free_zero = [&](int bound) {
    if (!staged.vertices_model_ || !staged.channels_model_ || !staged.channels_generated_ ||
        !staged.products_.empty() || masses_.size() <= 4 || bound >= 0 ||
        !factor.correction_basis.empty() || !options.high_energy.correction_basis.empty() ||
        !std::all_of(masses_.begin(), masses_.end(), [](const auto& m) { return m == "0"; }) ||
        std::any_of(staged.diagrams_.begin(), staged.diagrams_.end(),
                    [](const auto& d) { return !d.generated_ || d.shells.empty(); })) return false;
    for (const auto& v : staged.vertices_model_->vertices())
      if (v.legs.size() == particles_.size() &&
          std::is_permutation(v.legs.begin(),v.legs.end(),particles_.begin())) return false;
    staged.completed_.emplace("0",masses_);
    staged.report_ = {};
    staged.report_.route = "VanishingResiduesAndLocality";
    return true;
  };

  auto direct_sewing = [&]() -> const amp_expression& {
    std::vector<generation::plan> channel_plans;
    run("Generate independent lower-point factorization products", [&] {
      channel_plans = staged.generate_sewing_products(options.workers);
    });
    const int bound = options.high_energy.energy_bound.value_or(4 - static_cast<int>(masses_.size()));
    if (construct_pole_free_zero(bound)) {
      channel_plans = std::vector<generation::plan>{};
      staged.high_energy_result_ = staged.before_final_reduction_ = staged.completed_;
      staged.high_energy_report_ = {};
      staged.high_energy_report_.bound = bound;
      staged.high_energy_report_.route = staged.report_.route;
      staged.high_energy_report_.nodes_before_final_reduction = staged.completed_->leaf_count();
      staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
      report.final_method = method::sewing;
      return validate_and_publish();
    }
    std::vector<amplitude_item> individual_poles;
    // The local tensor fitter supports three or more massive vectors at five
    // points. Retain the poles of individual sewn trees for this case only.
    bool keep_poles = particles_.size() == 5 && bound == -1 && policy == generation_references::physical;
    if (keep_poles) {
      unsigned vectors = 0;
      for (const auto& name : particles_) {
        const auto& p = staged.vertices_model_->particle(name);
        if (p.mass == "0" || p.color != 1 || (p.spin2 != 0 && p.spin2 != 2)) keep_poles = false;
        vectors += p.spin2 == 2;
      }
      keep_poles = keep_poles && vectors >= 3;
    }
    sewing_selection selection;
    auto direct = [&](bool blocks, bool mutual_vectors = false, block_order order = block_order::coverage) {
      bool constructed = false;
      run(mutual_vectors ? "Sew with a common pair of null-vector reference spinors" :
              (order == block_order::alternative ? "Sew alternative blocks ordered by spin contraction work" :
               (blocks ? "Sew complete blocks and remaining model vertices" : "Sew elementary model vertices")), [&] {
        // Consume the immutable topology once. Elementary retries have no lower blocks.
        auto seed = staged.sew_model_trees(std::exchange(channel_plans, {}), report, mutual_vectors,
                                           keep_poles ? &individual_poles : nullptr,order,selection);
        if (!seed) return;
        constructed = true;
        staged.completed_ = std::move(seed);
        staged.before_final_reduction_ = staged.completed_;
        staged.completed_->reduce_with_factor_passes(1);
      });
      if (!constructed) return false;
      bool compacted = false;
      try {
        if (auto candidate = staged.compact_sewn_numerator(*staged.completed_)) {
          staged.completed_ = std::move(candidate);
          compacted = true;
        }
      } catch (const residue_unsupported&) {
        // The original seed is available for model structures outside the trial basis.
      } catch (const residue_singular&) {
        // External charts need not be available for all model inputs.
      } catch (const std::invalid_argument&) {
        // A model can lack independent exact parameter probes.
      }
      staged.high_energy_result_ = staged.completed_;
      staged.report_ = {};
      staged.report_.route = blocks && report.sewing_block_products ? "ModelBlockSewing" : "ModelVertexSewing";
      if (selection.changed_cover) staged.report_.route += "/SpinContractionOrder";
      if (selection.null_products) staged.report_.route += "/MasslessVectorBlocks";
      if (mutual_vectors) staged.report_.route += "/MutualVectorReferences";
      if (compacted) staged.report_.route += "+SingleSpinorNumerator";
      staged.report_.channels = staged.products_.size();
      staged.high_energy_report_ = {};
      staged.high_energy_report_.route = staged.report_.route;
      staged.high_energy_report_.bound = bound;
      staged.high_energy_report_.nodes_before_final_reduction = staged.before_final_reduction_->leaf_count();
      staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
      return true;
    };

    std::vector<int> colors;
    for (const auto& leg : particles_) {
      const auto& p = staged.vertices_model_->particle(leg);
      colors.push_back(p.color == 3 && leg == p.antiname ? -3 : p.color);
    }
    auto check_candidate = [&](const amp_expression& candidate) {
      Algebra tree;
      tree.setKinematics(candidate.import_masses(tree), {});
      const auto root = candidate.import_into(tree);
      auto exact = options.high_energy;
      if (exact.parameter_points.empty()) staged.bind_model_parameters(tree, root, exact, true, 71);
      return native_builtin_checks(staged, candidate, bound, exact.parameter_points,
                                   4, 1, 76121, colors, options.workers);
    };
    auto check = [&] { return check_candidate(staged.final_amplitude()); };
    auto failure = [](const auto& rows, bool include_energy) {
      for (const auto& row : rows)
        if (row.status != check_outcome::pass && (include_energy || row.kind != "HighEnergy"))
          return row.kind + " " + row.label + ": " + row.detail;
      return std::string();
    };
    auto record = [&](const std::string& why) {
      if (!report.second_attempt_reason.empty()) report.second_attempt_reason += "; ";
      report.second_attempt_reason += why;
    };
    // Only construction-model checks enter any choice below. The independent
    // Feynman model or a saved reference first enters after these steps.
    std::vector<builtin_check> checks;
    const auto nulls = staged.plan_null_blocks(channel_plans);
    const bool pole_reconstruction = !staged.products_.empty() && bound == 4 - int(particles_.size()) &&
        std::none_of(staged.vertices_model_->vertices().begin(), staged.vertices_model_->vertices().end(),
            [&](const auto& vertex) {
              return vertex.legs.size() == particles_.size() &&
                  std::is_permutation(vertex.legs.begin(), vertex.legs.end(), particles_.begin());
            });
    auto contour = [&](const null_block_plan& shift) {
      if (!shift.square || physical_only || !pole_reconstruction) return false;
      std::optional<sewn_contour> candidate;
      run("Sew all moving channels with one massless-vector shift", [&] {
        candidate = staged.sew_vector_contour(shift,channel_plans);
      });
      // Try one spectator exchange if the vector corner was left unreduced.
      // A compact first choice skips both regeneration and rescoring.
      bool exchanged = false;
      if (candidate && !candidate->compact && shift.vector_corner) {
        const auto swap = construction_detail::bose_spectators(
            *staged.channels_model_, particles_, shift.square, shift.angle);
        if (swap) run("Compare an equivalent ordering of the unshifted vectors", [&] {
          auto legs = particles_;
          std::swap(legs[swap->first], legs[swap->second]);
          try {
            amplitude alternate(legs, *staged.vertices_model_, *staged.channels_model_, policy);
            const auto plans = alternate.generate_sewing_products(options.workers);
            const auto trial = alternate.sew_vector_contour(shift, plans);
            if (!trial || trial->products != candidate->products) return;
            auto image = construction_detail::shorter_bose_image(
                candidate->expression, trial->expression, *swap, masses_);
            if (!image) return;
            candidate->expression = std::move(*image);
            candidate->compact = trial->compact;
            exchanged = true;
          } catch (const std::bad_alloc&) {
            throw;
          } catch (const std::exception& error) {
            record(std::string("Skipped the alternative vector ordering: ") + error.what());
          }
        });
      }
      while (candidate) {
        std::vector<builtin_check> audit;
        run("Check all residues, locality and high-energy behavior of the shifted sum",
            [&] { audit = check_candidate(candidate->expression); });
        const auto why = failure(audit,true);
        if (!audit.empty() && why.empty()) {
          checks = std::move(audit);
          break;
        }
        record("Discarded the massless-vector contour: " + (audit.empty() ? "no checks" : why));
        if (!candidate->compact && !exchanged) return false;
        exchanged = false;
        run("Retry with the original signed products", [&] {
          candidate = staged.sew_vector_contour(shift,{});
        });
      }
      if (!candidate) return false;
      staged.completed_ = staged.before_final_reduction_ = staged.high_energy_result_ = std::move(candidate->expression);
      staged.report_ = {};
      staged.report_.route = "ModelBlockSewing/MasslessVectorContour";
      if (candidate->compact) staged.report_.route += "+FourPointReduction";
      if (exchanged) staged.report_.route += "+BoseExchange";
      staged.report_.channels = staged.products_.size();
      staged.high_energy_report_ = {};
      staged.high_energy_report_.route = staged.report_.route;
      staged.high_energy_report_.bound = bound;
      staged.high_energy_report_.nodes_before_final_reduction =
          staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
      report.sewing_block_products = candidate->products;
      report.sewing_elementary_trees = 0;
      return true;
    };
    if (nulls.vector_corner && contour(nulls)) {
      report.final_method = method::sewing;
      return validate_and_publish();
    }
    const bool try_blocks_first = nulls.available && (!nulls.other_blocks || nulls.vector_corner);
    direct(true,false,try_blocks_first ? block_order::with_null_vectors : block_order::complete_currents);
    run("Check the continuation of the sewn amplitudes", [&] { checks = check(); });
    if (selection.null_products && options.progress) {
      options.progress("Massless-vector products: " + std::to_string(selection.null_products) +
                       ", elementary trees covered: " + std::to_string(selection.null_trees));
    }
    if (selection.null_products && (!failure(checks,true).empty() || (physical_only && !check_poles().empty()))) {
      const auto why = failure(checks,true);
      record("Reopened massless-vector blocks after " + (why.empty() ? "a nonphysical denominator" : why));
      channel_plans = generation::channel_plans(*staged.channels_model_,particles_);
      direct(true,false,block_order::complete_currents);
      run("Check the original sewn continuation", [&] { checks = check(); });
    }
    if (selection.changed_cover && !failure(checks,true).empty()) {
      record("Retried the usual complete-block order after " + failure(checks,true));
      channel_plans = generation::channel_plans(*staged.channels_model_,particles_);
      direct(true);
      run("Check the usual complete-block continuation", [&] { checks = check(); });
    } else if (report.sewing_block_products && particles_.size() % 2 && !failure(checks,false).empty()) {
      channel_plans = generation::channel_plans(*staged.channels_model_,particles_);
      if (direct(true,false,block_order::alternative)) {
        record("Tried an alternative complete-block order after " + failure(checks,false));
        run("Check the alternative complete-block continuation", [&] { checks = check(); });
      }
    }
    if (report.sewing_block_products && !failure(checks, false).empty()) {
      record("Reopened lower blocks: " + failure(checks, false));
      direct(false);
      run("Check the elementary sewn continuation", [&] { checks = check(); });
    }
    if (!failure(checks, false).empty() && direct(false,true)) {
      record("Tested the common external vector frame after " + failure(checks, false));
      run("Check the paired external vector continuation", [&] { checks = check(); });
    }
    if (!individual_poles.empty() && !failure(checks, false).empty()) {
      run("Fit local pole numerators with the poles of each sewn tree", [&] {
        amplitude trial(particles_,*staged.vertices_model_,*staged.channels_model_,policy);
        trial.products_ = staged.products_;
        trial.diagrams_ = std::move(individual_poles);
        trial.channels_generated_ = trial.diagrams_generated_ = true;
        Algebra tree(&staged.vertices_model_->algebra());
        tree.setKinematics(staged.completed_->import_masses(tree),{});
        auto fit_report = staged.report_;
        auto fit = massive_local_poles(tree,trial,*staged.vertices_model_,fit_report);
        if (!fit) return;
        amp_expression candidate(tree,*fit,masses_);
        auto audit = check_candidate(candidate);
        if (!failure(audit,false).empty()) return;
        record("Completed individual sewn poles after " + failure(checks,false));
        checks = std::move(audit);
        staged.report_ = std::move(fit_report);
        staged.report_.route += "+LocalSinglePoleNumerators";
        staged.completed_ = staged.before_final_reduction_ = std::move(candidate);
        staged.completed_->reduce_with_factor_passes(1);
        staged.high_energy_result_ = staged.completed_;
        staged.high_energy_report_.route = staged.report_.route;
        staged.high_energy_report_.nodes_before_final_reduction = staged.before_final_reduction_->leaf_count();
        staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
      });
    }
    individual_poles.clear(); // Release the per-tree arena before the remaining checks.
    // A local four-point difference becomes a pole when another current
    // attaches. Match it once at four points, before fitting parent residues.
    // Keep the previous routes for successful seeds and unsupported models.
    if (!failure(checks, false).empty() && particles_.size() >= 6 &&
        policy == generation_references::physical &&
        (std::count_if(particles_.begin(), particles_.end(), [&](const auto& name) {
           const auto& p = staged.vertices_model_->particle(name);
           return p.spin2 == 2 && p.color == 1 && p.mass != "0";
         }) >= 2 || std::any_of(particles_.begin(), particles_.end(), [&](const auto& name) {
           const auto& p = staged.vertices_model_->particle(name);
           return p.spin2 == 2 && p.color == 8 && p.mass == "0";
         }))) {
      run("Sew with local terms determined at four points", [&] {
        try {
          auto matched = generation::match_vector_blocks(*staged.vertices_model_, *staged.channels_model_);
          if (!matched) return;
          std::size_t trees = 0;
          auto candidate = generation::sew_matched_trees(*matched, particles_, trees);
          if (!trees || candidate.leaf_count() <= 1) return;
          const auto raw = candidate;
          candidate.reduce_with_factor_passes(1);
          auto audit = check_candidate(candidate);
          if (audit.empty() || !failure(audit, true).empty()) return;
          if (physical_only && !check_poles(&candidate).empty()) return;
          record("Replaced an incomplete seed with four-point matched trees");
          checks = std::move(audit);
          staged.completed_ = std::move(candidate);
          staged.before_final_reduction_ = raw;
          staged.high_energy_result_ = staged.completed_;
          staged.report_ = {};
          staged.report_.route = "FourPointMatchedSewing";
          staged.report_.channels = staged.products_.size();
          staged.high_energy_report_ = {};
          staged.high_energy_report_.route = staged.report_.route;
          staged.high_energy_report_.bound = bound;
          staged.high_energy_report_.nodes_before_final_reduction = raw.leaf_count();
          staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
          report.sewing_elementary_trees = trees;
          report.sewing_block_products = 0;
        } catch (const std::bad_alloc&) {
          throw;
        } catch (const std::exception& error) {
          record(std::string("Skipped four-point matching: ") + error.what());
        }
      });
    }
    if (!failure(checks, false).empty()) {
      run("Fit missing signed residues of the sewn seed", [&] {
        auto fit_report = staged.report_;
        auto repaired = staged.repair_sewn_residues(*staged.before_final_reduction_, colors, fit_report);
        if (!repaired) return;
        auto audit = check_candidate(*repaired);
        if (!failure(audit, false).empty()) return;
        record("Corrected sewn residue deficit: " + failure(checks, false));
        checks = std::move(audit);
        staged.report_ = std::move(fit_report);
        staged.completed_ = std::move(repaired);
        staged.report_.route += "+ResidueCompletion";
        staged.before_final_reduction_ = staged.completed_;
        staged.completed_->reduce_with_factor_passes(1);
        staged.high_energy_result_ = staged.completed_;
        staged.high_energy_report_.route = staged.report_.route;
        staged.high_energy_report_.nodes_before_final_reduction = staged.before_final_reduction_->leaf_count();
        staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
      });
    }
    // A unique null pair can support a complete contour even without
    // a balanced vector cut. Try it only after the direct and repaired
    // seeds have failed, before widening the ordinary pole fit.
    bool tried_planned_pair = false;
    if (!failure(checks, false).empty() && pole_reconstruction && !physical_only &&
        policy != generation_references::keep && particles_.size() >= 6 && !nulls.vector_corner) {
      if (auto pair = construction_detail::radiation_pair(*staged.vertices_model_, particles_)) {
        null_block_plan shift;
        shift.square = pair->first;
        shift.angle = pair->second;
        tried_planned_pair = shift.square == nulls.square && shift.angle == nulls.angle;
        contour(shift);
      }
    }
    // A reference continuation can introduce a pole even when each model
    // residue is correct. Give the existing factorization solver just the
    // sewn seed and its independently generated cuts. Never generate another
    // set of diagrams here. A free contact allowed by the model must be kept.
    if (!failure(checks, false).empty() && pole_reconstruction) {
      run("Project the sewn seed onto its physical factorization channels", [&] {
        amplitude trial = staged;
        amplitude_item input("0", masses_, {});
        input.expression = *staged.completed_;
        input.reduced_ = true;
        trial.diagrams_ = {std::move(input)};
        trial.diagrams_generated_ = true;
        try {
          const auto& projected = trial.complete_factorization(factor);
          auto audit = check_candidate(projected);
          if (!failure(audit, false).empty()) return;
          auto route = staged.report_.route;
          staged.report_ = trial.last_factorization();
          staged.report_.route = route + "+PoleProjection/" + staged.report_.route;
          staged.completed_ = staged.before_final_reduction_ = projected;
          staged.completed_->reduce_with_factor_passes(1);
          staged.high_energy_result_ = staged.completed_;
          staged.high_energy_report_.route = staged.report_.route;
          staged.high_energy_report_.nodes_before_final_reduction = projected.leaf_count();
          staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
          record("Projected the sewn seed after " + failure(checks, false));
          checks = std::move(audit);
        } catch (const reconstruction_unresolved& error) {
          record(std::string("Sewn pole projection unresolved: ") + error.what());
        } catch (const residue_singular& error) {
          record(std::string("Singular sewn pole projection: ") + error.what());
        }
      });
    }
    // A projection for mixed matter currents can be considerably shorter
    // than a shift. Preserve that route whenever it succeeds.
    if (!tried_planned_pair && !nulls.vector_corner && !failure(checks,false).empty()) contour(nulls);
    if (failure(checks, false).empty() && !failure(checks, true).empty()) {
      record("Local contact required by " + failure(checks, true));
      run("Complete the high-energy behavior of the sewn seed", [&] {
        auto energy = options.high_energy;
        if (!energy.workers) energy.workers = options.workers;
        // The explicit-expression overload keeps precisely this pole amplitude
        // and fits its local remainder. It cannot restart from other diagrams.
        try {
          staged.complete_high_energy(*staged.completed_, energy);
        } catch (const reconstruction_unresolved& error) {
          record(std::string("Local completion unresolved: ") + error.what());
          return;
        }
        staged.report_.route += "+ContactCompletion";
        staged.high_energy_report_.route = staged.report_.route + "/" + staged.high_energy_report_.route;
      });
    }
    if (failure(checks,false).empty()) staged.polish_sewn_poles(options.high_energy);
    report.final_method = method::sewing;
    const auto bad = check_poles();
    if (physical_only && !bad.empty())
      throw residue_unsupported("Model sewing leaves a nonphysical denominator: " + bad);
    return validate_and_publish();
  };
  if (requested == method::sewing) return direct_sewing();
  auto recover_by_sewing = [&](const std::string& reason) -> const amp_expression& {
    // Retain the old selector for successful processes. A failed intrinsic
    // reconstruction can still be complete when its full model trees are sewn.
    staged = *this;
    select_references(policy);
    report.second_attempt_reason = reason;
    return direct_sewing();
  };

  const bool may_learn_local = requested == method::automatic && model_inputs && !custom_inputs &&
      particles_.size() == 6 && !options.high_energy.energy_bound &&
      !supplied(staged.diagrams_) && !supplied(staged.products_) &&
      std::all_of(particles_.begin(), particles_.end(), [&](const auto& leg) {
        const auto& p = staged.vertices_model_->particle(leg);
        return p.color == 1 && p.mass != "0" && (p.spin2 == 0 || p.spin2 == 2);
      }) && std::none_of(staged.vertices_model_->vertices().begin(), staged.vertices_model_->vertices().end(),
                         [&](const auto& v) {
        return v.legs.size() == particles_.size() &&
               std::is_permutation(v.legs.begin(), v.legs.end(), particles_.begin());
      });
  bool tried_local = false;
  auto local_blocks = [&] {
    if (!may_learn_local || tried_local) return false;
    tried_local = true;
    std::optional<amp_expression> candidate;
    run("Reconstruct from local lower-point remainders", [&] {
      candidate = reconstruct_local_blocks(staged, *staged.vertices_model_, *staged.channels_model_, factor.workers);
    });
    if (!candidate) return false;
    staged.completed_ = std::move(candidate);
    staged.before_final_reduction_ = staged.high_energy_result_ = staged.completed_;
    staged.report_ = {};
    staged.report_.route = "LocalLowerPointRemainders";
    staged.report_.channels = staged.products_.size();
    staged.high_energy_report_ = {};
    staged.high_energy_report_.route = staged.report_.route;
    staged.high_energy_report_.bound = 4 - static_cast<int>(particles_.size());
    staged.high_energy_report_.nodes_before_final_reduction =
        staged.high_energy_report_.nodes_after_final_reduction = staged.completed_->leaf_count();
    return true;
  };
  auto ordinary = [&] {
    // Three vector polarizations admit a small local basis (one mixed chain
    // times an angle-square pair). Try this before the broad diagram fit.
    if (may_learn_local && std::count_if(particles_.begin(), particles_.end(), [&](const auto& name) {
          return staged.vertices_model_->particle(name).spin2 == 2;
        }) == 3 && local_blocks()) return;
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
        std::vector<numerator_shell> allowed;
        if (physical_only)
          for (const auto& product : staged.products_)
            allowed.insert(allowed.end(), product.shells.begin(), product.shells.end());
        for (const auto& candidate : options.symmetry_candidates) {
          if (candidate.import_masses(tree) != expected) continue;
          const auto root = candidate.import_into(tree);
          if (physical_only && !validation_detail::nonphysical_factors(tree, root, allowed).empty()) continue;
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
      const auto bound = options.high_energy.energy_bound.value_or(4 - int(masses_.size()));
      if (!construct_pole_free_zero(bound)) staged.complete_factorization(factor);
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
  };
  auto attempt = [&](method choice, bool strict) {
    report.final_method = choice;
    if (choice == method::ordered) {
      run("Generate lower-point factorization products", [&] { staged.generate_factorization_products(options.workers); });
      reconstruct_from_cuts(strict);
    } else {
      ordinary();
    }
    auto bad = check_poles();
    if (strict && !bad.empty())
      throw residue_unsupported("final expression has a displayed nonphysical denominator: " + bad);
    return bad;
  };

  const method other = decision.first == method::ordered ? method::ordinary : method::ordered;
  std::string bad;
  try {
    bad = attempt(decision.first, physical_only);
  } catch (const reconstruction_unresolved& first) {
    if (decision.first == method::ordinary && local_blocks()) {
      report.second_attempt_reason = first.what();
      return validate_and_publish();
    }
    if (!can_switch) {
      if (requested == method::automatic && sewing_inputs)
        return recover_by_sewing(first.what());
      throw;
    }
    report.second_attempt_reason = first.what();
    staged = *this;
    select_references(policy);
    try {
      attempt(other, physical_only);
    } catch (const reconstruction_unresolved& second) {
      const auto why = report.second_attempt_reason + "; alternate reconstruction: " + second.what();
      if (sewing_inputs) return recover_by_sewing(why);
      throw reconstruction_unresolved(why);
    }
    return validate_and_publish();
  }
  if (can_switch && !bad.empty()) {
    // Keep the first candidate while looking for a physical alternative. Pole
    // content and symbolic complexity determine which one goes to validation.
    report.second_attempt_reason = "displayed nonphysical denominator: " + bad;
    amplitude original = staged;
    bool keep_other = false;
    try {
      const auto other_bad = attempt(other, other == method::ordered);
      const auto& a = staged.final_amplitude();
      const auto& b = original.final_amplitude();
      keep_other = amplitude_form_size{a.complexity(), a.leaf_count(), other_bad.empty()}
                      .preferred_to({b.complexity(), b.leaf_count(), false});
    } catch (const reconstruction_unresolved& error) {
      report.second_attempt_reason += "; alternate reconstruction: " + std::string(error.what());
    }
    if (!keep_other) {
      staged = std::move(original);
      report.final_method = decision.first;
    }
  }
  return validate_and_publish();
}
} // namespace hepcat
