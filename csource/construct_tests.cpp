#include "amplitude.hpp"
#include "bose_contour.hpp"
#include "model_expression.hpp"

#include <algorithm>

#include <stdexcept>

using namespace hepcat;
namespace {
void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}
} // namespace

int main(int argc, char **argv) {
  require(argc == 2, "supply the model directory");
  const std::vector<std::string> masses{"m", "m", "0", "0"};
  auto score = [&](const std::string &expression) {
    return amp_expression(expression, masses).complexity();
  };
  require(score("0") == 0 && score("Power[Plus[x,y],2]") == 3,
          "additive complexity");
  require(score("Power[Plus[x,y],12]") == 13, "positive power expansion");
  require(score("Times[MomProd[1,2],Power[Plus[x,y],-2]]") == 9,
          "denominator opacity");
  require(score("Times[2,MomProd[1,2],Mom[1]]") == 13,
          "numerator momentum degree");

  // These regressions exercise the preexisting automatic, ordered, and
  // lower-block routes. The flagged defaults are covered in sewing_model_tests.
  model vertices(argv[1], 3), channels = model(argv[1], 4, vertices.parameter_scope(), 7).without_sewing_flags();
  amplitude process({"e", "E", "A.+", "A.-"}, vertices, channels);
  construct_options options;
  options.workers = 2;
  options.validation.seed = 4711;
  std::vector<std::string> stages;
  options.progress = [&](const auto &name) { stages.push_back(name); };
  auto physical = process.construct(options);
  require(!physical.discarded_remainder() && physical.complexity() == 10,
          "final reduction");
  require(process.last_construction().validation.passed() && stages.size() == 4,
          "stages or validation");
  amplitude partner({"e","E","A.+","A.-"},vertices,channels);
  construct_options transported;
  transported.workers=1;
  transported.validation.seed=81931;
  transported.validation.points=10000;
  transported.symmetry_candidates.emplace_back("0",process.external_masses());
  transported.symmetry_candidates.emplace_back("Times[Rational[-3,2],"+physical.str()+"]",process.external_masses());
  transported.reference_amplitude=physical;
  partner.construct(transported);
  require(partner.last_factorization().route=="ConstructiveSymmetry" &&
          partner.last_construction().validation.passed() && partner.diagrams().empty(),"target residues must reject zero and determine the signed rational normalization");

  auto diagram_count = process.diagrams().size();
  auto channel_count = process.factorization_products().size();
  options.reference_amplitude.emplace("0", process.external_masses());
  bool failed = false;
  try {
    process.construct(options);
  } catch (const construction_validation_error &error) {
    failed = !error.report.passed();
  }
  require(failed && process.final_amplitude().str() == physical.str() &&
              process.last_construction().validation.passed(),
          "failed validation replaced a good result");
  options.reference_amplitude.reset();
  options.pole_preference = generation_references::cyclic;
  process.construct(options);
  require(process.diagrams().size() == diagram_count &&
              process.factorization_products().size() == channel_count,
          "switching pole policy duplicated rows");
  require(process.last_construction().validation.passed(),
          "cyclic construction failed");

  // Expand the displayed Bose kernel independently. A signed comparison
  // catches wrong multiplicities which tests of the full expression miss.
  for (bool physical_poles : {true, false}) {
    std::vector<std::string> legs{"A.-","e","A.-","A.-","E","A.-"};
    amplitude line(legs, vertices, channels);
    construct_options settings;
    settings.workers = 1;
    settings.validation.seed = 72341;
    settings.pole_preference = physical_poles ? generation_references::physical : generation_references::cyclic;
    settings.reference_amplitude = channels.retrieve_amplitude(legs);
    const auto& result = line.construct(settings);
    require(line.last_factorization().route == "EqualHelicityDiracLine", "missing certified line");
    const auto form = result.permutation_form();
    require(form && form->legs == std::vector<int>({1,3,4,6}), "incorrect Bose group");
    Algebra tree;
    const Id seed = tree.parse(form->summand);
    auto order = form->legs;
    std::vector<Id> terms;
    do {
      std::vector<Id> labels;
      for (std::size_t k = 1; k <= legs.size(); ++k) labels.push_back(tree.integer(k));
      for (std::size_t k = 0; k < order.size(); ++k) labels[form->legs[k]-1] = tree.integer(order[k]);
      terms.push_back(model_detail::relabel_external(tree, seed, labels));
    } while (std::next_permutation(order.begin(), order.end()));
    identity_check_options probe;
    probe.seed = 72342;
    require(result.check_identity(amp_expression(tree, tree.add(terms), line.external_masses()), probe).passed(),
            "displayed permutation sum changed the signed amplitude");
  }

  // Both choices must reproduce the signed amplitude with an interleaved
  // mixed-helicity Dirac line. The model carrying the comparison has only
  // physical denominators, so the cyclic check also detects a wrong gauge.
  for (bool physical_poles : {true, false}) {
    const std::vector<std::string> legs{"A.-","e","A.+","A.-","E","A.+"};
    amplitude mixed(legs, vertices, channels);
    construct_options settings;
    settings.workers = 1;
    settings.validation.seed = 914897;
    settings.pole_preference = physical_poles ? generation_references::physical : generation_references::cyclic;
    settings.reference_amplitude = channels.retrieve_amplitude(legs);
    const auto& result = mixed.construct(settings);
    require(mixed.last_factorization().route == "MixedHelicityDiracLine", "missing mixed Dirac line");
    require(channels.nonphysical_denominators(legs,result).empty() == physical_poles,
            "wrong mixed-current pole class");
    require(mixed.last_construction().validation.passed(), "mixed line failed its signed checks");
  }

  // Five massless vectors with a single opposite helicity have cubic
  // diagrams, including unphysical individual poles, but no nonzero cuts.
  const model sm(argv[1], 1, "SM"), sm_cuts = model(argv[1], 2, "SM", 5).without_sewing_flags();
  {
    using construction_detail::radiation_pair;
    require(radiation_pair(sm, {"ne","E","A.+","Z","W-","h"}) == std::pair{1,3} &&
            radiation_pair(sm, {"ne","E","A.-","Z","W-","h"}) == std::pair{3,1} &&
            radiation_pair(sm, {"b","B","A.+","G.+","b","B"}) == std::pair{4,3} &&
            radiation_pair(sm, {"Z","A.-","Z","A.+","W+","W-"}) == std::pair{2,4},
            "keep the physical vector spinor fixed in a two-null-leg continuation");
    require(!radiation_pair(sm, {"ne","Ne","W+","W-","Z","h"}) &&
            !radiation_pair(sm, {"ne","Ne","A.+","W+","W-","h"}) &&
            !radiation_pair(sm, {"e","E","A.+","Z","Z","h"}),
            "radiation fallback needs exactly two massless legs including a vector");
    // Relabel a shorter lower-block contour, with all three kinds of
    // external slots represented. The shifted legs must stay fixed.
    const std::vector<std::string> legs{"c","C","G.+","G.-","G.+","G.-"};
    const auto pair = construction_detail::bose_spectators(sm,legs,4,3);
    require(pair && *pair == construction_detail::spectator_pair{4,5}, "wrong Bose spectators");
    require(!construction_detail::bose_spectators(sm,{"c","C","G.+","G.-","A.+","G.-"},4,3) &&
            !construction_detail::bose_spectators(sm,{"c","C","G.+","G.-","G.+","G.+"},4,3),
            "cannot exchange different fields, equal helicities or shifted legs");
    const std::vector<std::string> masses6{"m","m","0","0","0","0"};
    const std::string target = R"(Times[ColorIndex[5],SpinorChain[Spinor["Helicity","Square",5],Mom[Multiparticle[1,6]],Spinor["Helicity","Angle",4]]])";
    const amp_expression original("Times[2,MomProd[3,4],Power[PropDen[Mom[Multiparticle[3,4]],0],-1],"+target+"]",masses6);
    const amp_expression partner(R"(Times[ColorIndex[6],SpinorChain[Spinor["Helicity","Square",6],Mom[Multiparticle[1,5]],Spinor["Helicity","Angle",4]]])",masses6);
    const auto image = construction_detail::shorter_bose_image(original,partner,*pair,masses6);
    Algebra check;
    require(image && validation_detail::import_expression(check,*image) == check.parse(target) &&
            !construction_detail::shorter_bose_image(partner,original,*pair,masses6),
            "Bose transport must restore all target labels and retain the smaller contour");
    const amp_expression simple("Plus[a,b,c,d,e,f]", masses6), costly("MomProd[5,6]", masses6);
    require(costly.leaf_count() < simple.leaf_count() && costly.complexity() > simple.complexity() &&
            !construction_detail::shorter_bose_image(simple,costly,*pair,masses6),
            "fewer leaves cannot justify a higher momentum-weighted score");
    const amp_expression dot("MomProd[1,1]", masses6), mass_squared("Power[m,2]", masses6);
    require(dot.leaf_count() == mass_squared.leaf_count() &&
            construction_detail::shorter_bose_image(dot,mass_squared,*pair,masses6) &&
            !construction_detail::shorter_bose_image(mass_squared,mass_squared,*pair,masses6),
            "equal leaf counts need a strict score improvement");
    const auto photons = construction_detail::bose_spectators(
        sm,{"e","E","A.+","A.-","A.-","A.+","A.+"},4,3);
    require(photons && *photons == construction_detail::spectator_pair{4,5},
            "Bose spectator choice must not be tied to a field or multiplicity");
  }
  using method = reconstruction_method;
  // A nonzero pure-vector sector need not have any balanced cuts.
  // Check both conjugate chiral branches and the full independent color span.
  for (bool flip : {false, true}) {
    const auto plus = flip ? "G.-" : "G.+", minus = flip ? "G.+" : "G.-";
    amplitude gluons({plus, plus, plus, plus, minus, minus}, sm, sm_cuts);
    construct_options settings;
    settings.workers = 2;
    settings.method = method::sewing;
    settings.validation.seed = 861887;
    settings.validation.points = 10000;
    const auto& result = gluons.construct(settings);
    const auto& report = gluons.last_construction();
    const auto& rows = report.validation.checks;
    require(report.validation.passed() && result.str() != "0" &&
            result.str().find("NullChannelBranch") == std::string::npos &&
            gluons.last_factorization().route.find("MasslessVectorContour") != std::string::npos &&
            std::count_if(rows.begin(), rows.end(), [](const auto& row) {
              return row.kind == "Physical" && row.status == check_outcome::pass;
            }) == 14, "unbalanced chiral vector channels were lost or continued on the wrong branch");
  }
  // Four scalar legs require the model contact as well as the pole trees.
  // The mixed photon orderings must share a reference at general kinematics.
  // At five points a scalar lower block replaces a disjoint group of trees.
  for (const auto& legs : std::vector<std::vector<std::string>>{
          {"h", "h", "h", "h"}, {"e", "E", "A.+", "A.-"}, {"h", "h", "h", "h", "h"}}) {
    amplitude sewn(legs, sm, sm_cuts);
    construct_options settings;
    settings.method = method::sewing;
    settings.workers = 1;
    settings.validation.seed = 719021;
    // The computation and its final validation share a growth assumption,
    // unless the caller supplies a distinct bound for the independent check.
    settings.high_energy.energy_bound = 2;
    if (legs.size() == 5) settings.validation.energy_bound = 1;
    settings.reference_amplitude = sm_cuts.retrieve_amplitude(legs);
    sewn.construct(settings);
    const auto& report = sewn.last_construction();
    const auto label = std::string("Fixed-angle E^") + (legs.size() == 5 ? "1" : "2");
    require(std::any_of(report.validation.checks.begin(), report.validation.checks.end(), [&](const auto& row) {
              return row.kind == "HighEnergy" && row.label == label;
            }), "final validation must honor declared and independently overridden energy bounds");
    require(report.validation.passed() && report.final_method == method::sewing &&
            (legs.size() == 4 ? report.sewing_elementary_trees != 0 : report.sewing_block_products != 0),
            "model sewing must retain scalar contacts, share external references, and combine lower blocks");
    if (legs.size() == 5) {
      amplitude prepared(legs, sm, sm_cuts);
      prepared.generate_factorization_products(2);
      const auto target_count = prepared.factorization_products().size();
      amplitude copy = prepared;
      copy.construct(settings);
      require(target_count > 0 && copy.factorization_products().size() == target_count &&
              copy.last_construction().sewing_block_products == report.sewing_block_products &&
              copy.final_amplitude().str() == sewn.final_amplitude().str(),
              "pre-generated signed targets must sew the same lower blocks as one-pass construction");
    }
  }
  // Two helicity representatives exercise the vanishing and nonzero minimal
  // three-vector corners and retain their physical pair pole.
  for (const char* helicity : {"G.+", "G.-"}) {
    const std::vector<std::string> legs{"u","U","G.+",helicity,"h"};
    amplitude process(legs, sm, sm_cuts);
    construct_options settings;
    settings.workers = 1;
    settings.method = method::sewing;
    settings.validation.seed = 690173;
    settings.validation.points = 10000;
    settings.reference_amplitude = sm_cuts.retrieve_amplitude(legs);
    const auto& result = process.construct(settings);
    require(process.last_factorization().route.find("MutualVectorReferences") != std::string::npos &&
            sm_cuts.nonphysical_denominators(legs,result).empty() && process.last_construction().validation.passed(),
            "mutually referenced spin-one currents must keep signed colors and physical poles");
  }
  require(sm.has_vanishing_transverse_boundary(5) && !sm.has_vanishing_transverse_boundary(6) &&
          vertices.has_vanishing_transverse_boundary(5) && vertices.has_vanishing_transverse_boundary(6) &&
          vertices.has_vanishing_transverse_boundary(7) && !vertices.has_vanishing_transverse_boundary(8),
          "model boundary declaration at the wrong multiplicity");
  // Stop at the first stage to exercise the public selector without running
  // a high-multiplicity construction for each eligibility boundary.
  auto first_stage = [](amplitude candidate, construct_options settings) {
    struct stage { std::string name; };
    settings.progress = [](const std::string& name) { throw stage{name}; };
    try { candidate.construct(settings); }
    catch (const stage& selected) { return selected.name; }
    throw std::runtime_error("missing construction stage");
  };
  const std::string cuts_first = "Generate lower-point factorization products";
  const std::string line_first = "Sum emissions on a certified Dirac line";
  const std::string diagrams_first = "Generate and reduce";
  const std::vector<std::string> five{"e","E","A.+","A.+","A.-"};
  const std::vector<std::string> six{"e","E","E","e","A.+","A.-"};
  const std::vector<std::string> seven{"A.+","e","A.-","A.+","E","A.+","A.-"};
  construct_options automatic;
  require(first_stage(amplitude(five, vertices, channels), automatic) == cuts_first &&
          first_stage(amplitude(seven, vertices, channels), automatic) == line_first &&
          first_stage(amplitude({"m","M","h","A.+","A.-"}, sm, sm_cuts), automatic) == diagrams_first,
          "physical radiation routing must use the complete external spin content");
  require(first_stage(amplitude({"e","E","E","e","A.+"}, vertices, channels), automatic) == diagrams_first &&
          first_stage(amplitude({"e","E","A.+","A.+","A.-","A.-"}, sm, sm_cuts), automatic) == line_first,
          "a certified minimal line does not require a shift-boundary declaration");
  auto manual = amplitude(seven, vertices, channels);
  manual.add_diagram("0");
  require(first_stage(manual, automatic) == diagrams_first, "automatic ordered choice ignored a supplied diagram");
  automatic.pole_preference = generation_references::cyclic;
  require(first_stage(amplitude(six, vertices, channels), automatic) == cuts_first &&
          first_stage(amplitude(five, vertices, channels), automatic) == diagrams_first &&
          first_stage(amplitude(seven, vertices, channels), automatic) == line_first,
          "cyclic routing used physical-reference performance data");
  construct_options selection;
  selection.workers = 1;
  selection.validation.points = 10000;
  selection.validation.seed = 85891;
  amplitude radiation({"A.+", "A.+", "A.+", "W+", "W-"}, sm, sm_cuts);
  amplitude vectors({"W+", "W-", "h", "h", "h"}, sm, sm_cuts);
  vectors.construct(selection);
  require(vectors.last_construction().first_method == method::ordered &&
          vectors.last_construction().final_method == method::ordered &&
          vectors.diagrams().empty(), "automatic ordered-first construction used the ordinary path");
  selection.method = method::ordinary;
  auto ordinary_form = radiation.construct(selection);
  require(radiation.last_construction().final_method == method::ordinary &&
          radiation.last_construction().second_attempt_reason.empty() &&
          !sm_cuts.nonphysical_denominators(radiation.particles(), ordinary_form).empty(),
          "forced ordinary switched to ordered to remove an apparent pole");
  selection.reference_amplitude = ordinary_form;
  selection.method = method::ordered;
  auto ordered_form = radiation.construct(selection);
  require(radiation.last_construction().final_method == method::ordered &&
          radiation.last_construction().second_attempt_reason.empty() &&
          sm_cuts.nonphysical_denominators(radiation.particles(), ordered_form).empty(),
          "forced ordered did not return the physical alternative");
  selection.method = method::automatic;
  radiation.construct(selection);
  require(radiation.last_construction().first_method == method::ordinary &&
          radiation.last_construction().final_method == method::ordered &&
          !radiation.last_construction().second_attempt_reason.empty() &&
          radiation.final_amplitude().str() == ordered_form.str(),
          "automatic pole comparison did not keep the physical alternative");
  selection.method = method::ordinary;
  selection.require_physical_poles = true;
  try {
    radiation.construct(selection);
    throw std::logic_error("forced ordinary silently switched under a strict pole requirement");
  } catch (const std::runtime_error& error) {
    require(std::string(error.what()).find("nonphysical denominator") != std::string::npos, "wrong strict pole error");
  }
  require(radiation.final_amplitude().str() == ordered_form.str(), "failed forced run replaced the prior result");
  selection.ordered_transverse_reconstruction = true;
  try {
    radiation.construct(selection);
    throw std::logic_error("conflicting method overrides were accepted");
  } catch (const std::invalid_argument&) {}

  // Change every supplied residue while keeping the cubic amplitudes fixed.
  // Only the single-cut inputs can determine the new overall coefficient.
  {
    const std::vector<std::string> legs{"e", "E", "A.+", "A.-", "A.-", "A.-"};
    model lower(argv[1], 4, vertices.parameter_scope(), 6);
    amplitude generated(legs, vertices, lower, generation_references::physical);
    generated.generate_factorization_products(1);
    auto scaled = generated;
    auto extra = [](const amp_expression &x) { return "Times[-3," + x.str() + "]"; };
    for (const auto &row : generated.factorization_products()) {
      const auto rest = row.expression.discarded_remainder();
      scaled.add_prepared_factorization_product(extra(row.expression), row.shells.at(0),
                                                rest ? extra(*rest) : "0");
    }
    construct_options ordered;
    ordered.method = method::ordered;
    ordered.workers = 1;
    ordered.validation.seed = 7517;
    ordered.validation.points = 10000;
    const auto &result = scaled.construct(ordered);
    const amp_expression expected("Times[-2," + lower.retrieve_amplitude(legs).str() + "]", scaled.external_masses());
    identity_check_options check;
    check.samples = 256;
    check.seed = 18297;
    require(expected.check_identity(result, check).passed() && scaled.diagrams().empty(),
            "ordered cubic fit ignored the signed normalization of the supplied cuts");
  }

  for (const std::string isolated : {"G.+", "G.-"}) {
    const auto other = sm.antiparticle(isolated);
    amplitude gluons({other, other, other, other, isolated}, sm, sm_cuts);
    construct_options zero_options;
    zero_options.workers = 1;
    zero_options.validation.seed = 49117;
    require(gluons.construct(zero_options).str() == "0" && !gluons.diagrams().empty() &&
                gluons.last_factorization().route == "VanishingResiduesAndLocality" &&
                gluons.last_construction().validation.passed(),
            "massless pole-free amplitude with negative energy dimension");
  }

  {
    const model diagrams(std::filesystem::path(argv[1]).parent_path() / "tests/reference-models/calchep",1,"SM");
    const std::vector<std::string> single_minus{"G.-","G.+","G.+","G.+","G.+"};
    amplitude vanishing(single_minus,sm,sm_cuts,diagrams);
    construct_options direct;
    direct.method = method::sewing;
    direct.workers = 1;
    direct.validation.points = 10000;
    direct.validation.seed = 719067;
    const auto& result = vanishing.construct(direct);
    const auto& report = vanishing.last_construction().validation;
    require(result.str() == "0" && vanishing.diagrams().empty() &&
            vanishing.last_factorization().route == "VanishingResiduesAndLocality" && report.passed() &&
            std::any_of(report.numerical.begin(),report.numerical.end(),[&](const auto& row) {
              return row.kind == "Feynman" && row.compared == direct.validation.points && row.failures == 0;
            }), "direct sewing must certify the single-minus tree and compare its signed cancellation");
  }

  // Both chiralities of the nonvanishing five-gluon tree require a
  // simultaneous solution in the independent SU(3) components.
  for (unsigned negative : {2u, 3u}) {
    std::vector<std::string> legs(5, "G.+");
    std::fill(legs.end() - negative, legs.end(), "G.-");
    amplitude gluons(legs, sm, sm_cuts);
    gluons.generate_diagrams(1).generate_factorization_products(1);
    const auto &answer = gluons.complete_factorization(1);
    const auto &fit = gluons.last_factorization();
    require(answer.str() != "0" && answer.complexity() <= 6 &&
                fit.route == "ColorCoefficients" && fit.rank > 0 && fit.validation_samples > 0,
            "chiral five-vector completion from the lower-point amplitudes");
  }

  process.add_diagram("0");
  options.pole_preference = generation_references::physical;
  process.construct(options);
  require(process.diagrams().size() == diagram_count + 1,
          "manual row lost during policy change");
}
