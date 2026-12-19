#include "adjoint_frame.hpp"
#include "adjoint_mhv.hpp"
#include "sewing_blocks.hpp"
#include "sewing_reuse.hpp"
#include "generation_current.hpp"
#include "generation_sew.hpp"
#include "high_energy_chart.hpp"
#include "native_fit.hpp"
#include "pole_fit.hpp"
#include "validation_color.hpp"

#include <algorithm>
#include <array>
#include <set>

namespace hepcat::generation {
bool minimal_adjoint_pair(const model& m, const std::string& species) {
    // The signed helicity sum represents one minimal gauge interaction.
    // A chiral deformation, an additional independent interaction or
    // nonconjugate couplings need a different continuation.
    std::array<std::optional<std::pair<Id,mpq_class>>,2> helicities;
    for (std::size_t index=0; index<m.vertices().size(); ++index) {
        const auto& v=m.vertices()[index];
        if (v.legs.size()!=3 || !std::all_of(v.legs.begin(),v.legs.end(),
            [&](const auto& name){ return m.particle(name).name==species; })) continue;
        if (v.pending_constructive_derivation) return false;
        auto cubic=minimal_vector_cubic(m, vertex{index,{1,2,3}});
        if (!cubic || helicities[cubic->angle]) return false;
        const bool repeated_positive = v.legs[cubic->first_slot]==species;
        if (repeated_positive==cubic->angle ||
            (v.legs[cubic->second_slot]==species)!=repeated_positive ||
            (v.legs[3-cubic->first_slot-cubic->second_slot]==species)==repeated_positive) return false;
        helicities[cubic->angle]=std::make_pair(v.factor,cubic->normalization);
    }
    if (!helicities[0] || !helicities[1] || *helicities[0]!=*helicities[1]) return false;
    return true;
}

namespace {
using ids = std::vector<Id>;
using legs = std::vector<std::string>;

legs set_masses(Algebra& a, const model& m, const legs& external) {
    ids masses;
    legs names;
    for (const auto& leg : external) {
        names.push_back(m.particle(leg).mass);
        masses.push_back(a.parse(names.back()));
    }
    a.setKinematics(masses, {});
    return names;
}

// Two antisymmetric cubic spinor currents leave one local pairing
// difference on their common bridge. Determine its weight with and
// without that difference at exact model and kinematic points, then test fresh points.
std::optional<mpq_class> match_adjoint(const model& m, const model& lower, const legs& p) {
    const auto& species = m.particle(p.front()).name;
    if (!std::all_of(p.begin(), p.end(), [&](const auto& name) {
            return m.particle(name).name == species;
        })) return {};
    if (!minimal_adjoint_pair(m,species)) return {};
    Algebra a(&m.algebra());
    set_masses(a, m, p);
    const auto trees = spinor_tree_plans(m, p);
    if (trees.empty()) return {};
    ids exchange, unit;
    for (const auto& tree : trees) {
        auto bare = sew_adjoint_tree(a, m, p, tree, species, 0);
        auto plus = sew_adjoint_tree(a, m, p, tree, species, 1);
        if (!bare || !plus) return {};
        exchange.push_back(*bare);
        unit.push_back(*plus);
    }
    const Id target = validation_detail::import_expression(a, lower.retrieve_amplitude(p));
    const Id base = a.add(std::move(exchange));
    const Id local = a.add({a.add(std::move(unit)), a.mul({a.integer(-1), base})});
    const ids roots{target, base, local};
    const std::vector<int> colors(4,8);
    validation_detail::fundamental_color_projections projection(a, colors);
    const auto components = projection.independent_components(roots);
    if (components.empty()) return {};
    std::optional<mpq_class> coefficient;
    for (bool control : {false, true}) {
        const auto parameters = pole_fit::model_points(a, m, roots,
            control ? std::vector<unsigned>{267,279} : std::vector<unsigned>{231,243}, control);
        if (parameters.empty()) return {};
        bool measured = false;
        for (const auto& point : parameters) {
            unsigned accepted = 0;
            for (unsigned j=0; j<24 && accepted<4; ++j) try {
                for (const auto& row : components) {
                    const auto data = external_point_components(a, row, (control ? 4745 : 8363)+j, point);
                    for (unsigned k=0; k<4; ++k) {
                        const mpq_class delta = data[0][k]-data[1][k];
                        const mpq_class& basis = data[2][k];
                        if (basis != 0) {
                            if (!coefficient && !control) coefficient = delta/basis;
                            measured = true;
                        }
                        if (coefficient ? *coefficient*basis != delta : delta != 0) return {};
                    }
                }
                ++accepted;
            } catch (const residue_singular&) {}
            if (accepted < 4) return {};
        }
        if (!coefficient || !measured) return {};
    }
    return coefficient;
}

// For a renormalizable four-scalar amplitude the momentum-independent local
// tensor is 1. Two massive vector legs give one angle and one square
// contraction. Infer the scalar couplings from the actual cubic sum and
// four-point target so a cubic-only model needs no elementary quartic input.
ids scalar_contact_basis(Algebra& a, const model& m, const legs& p, Id exchange, Id target) {
    ids vector_slots;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const auto& particle = m.particle(p[i]);
        if (particle.color != 1) return {};
        if (particle.spin2 == 2 && particle.mass != "0") vector_slots.push_back(a.integer(i+1));
        else if (particle.spin2 != 0) return {};
    }
    if (!vector_slots.empty() && vector_slots.size() != 2) return {};

    std::set<Id> masses;
    for (const auto& particle : m.particles())
        if (particle.mass != "0") masses.insert(a.parse(particle.mass));
    Id unit = a.integer(1);
    for (Id mass : a.masses())
        if (mass != a.integer(0)) { unit = mass; break; }
    if (!vector_slots.empty()) unit = a.masses()[a.leg(vector_slots.front())-1];
    const auto weights = pole_fit::local_scalar_weights(a, exchange, target, masses, unit);
    Id tensor = a.integer(1);
    if (!vector_slots.empty()) {
        ids brackets{a.pow(unit, -2)};
        for (const auto& chirality : {"\"Angle\"", "\"Square\""}) {
            ids endpoints;
            for (Id slot : vector_slots)
                endpoints.push_back(a.call("Spinor", {a.atom("\"Spin\""), a.atom(chirality), slot}));
            brackets.push_back(a.call("SpinorChain", std::move(endpoints)));
        }
        tensor = a.mul(std::move(brackets));
    }
    ids basis;
    for (Id weight : weights) basis.push_back(a.mul({weight, tensor}));
    return basis;
}

// Learn C4 = A4 - sum(exchanges) - existing contacts. Use a local basis,
// never an expression that contains a pole or an internal spinor. Normalize
// with the model's own couplings before solving for rational coefficients.
std::optional<amp_expression> match_block(const model& m, const model& lower, const legs& p,
                                          std::array<mpq_class,3>* open) {
    Algebra a(&m.algebra());
    auto names = set_masses(a, m, p);
    auto trees = spinor_tree_plans(m, p);
    resolve_diagram_colors(trees, m, p);
    ids raw;
    // Three pairings of four vector dyads for each type of exchanged
    // polarization sum. A scalar-vector contact can already be present.
    std::array<ids, 7> groups;
    for (const auto& tree : trees) {
        if (tree.terms.empty()) continue;
        const auto& term = tree.terms.front();
        const Id value = sew_four_point_current(a, m, p, tree);
        raw.push_back(value);
        if (term.edges.empty()) {
            groups.back().push_back(value);
            continue;
        }
        auto basis = vector_contact_basis(a, m, p, tree);
        if (basis.empty()) continue;
        if (basis.size() != 3 || term.edges.size() != 1) return {};
        const unsigned offset = m.particle(term.edges.front().particle_a).mass == "0" ? 3 : 0;
        for (unsigned j = 0; j < 3; ++j) groups[offset+j].push_back(basis[j]);
    }
    ids roots{validation_detail::import_expression(a, lower.retrieve_amplitude(p)), a.add(std::move(raw))};
    if (open && (groups[0].empty() || !groups[3].empty() || !groups[6].empty())) return {};
    for (auto& group : groups)
        if (!group.empty()) roots.push_back(a.add(std::move(group)));
    bool infer_scalar_contact = roots.size() == 2 && !open;
    if (infer_scalar_contact) {
        auto basis = scalar_contact_basis(a, m, p, roots[1], roots[0]);
        roots.insert(roots.end(), basis.begin(), basis.end());
    }
    if (roots.size() == 2) return {};
    fit_detail::sparse_system system(roots.size() - 2);
    const auto fit = pole_fit::model_points(a, m, roots, {831, 835}, infer_scalar_contact);
    if (fit.empty()) return {};
    for (const auto& point : fit) {
        unsigned accepted = 0;
        for (unsigned j = 0; j < 32 && accepted < 6; ++j) try {
            auto sample = external_point_components(a, roots, 93831+j, point);
            for (unsigned k = 0; k < 4; ++k) {
                std::vector<mpq_class> row;
                for (std::size_t i = 2; i < sample.size(); ++i) row.push_back(sample[i][k]);
                if (!system.add(row, 0, sample[0][k] - sample[1][k])) return {};
            }
            ++accepted;
        } catch (const residue_singular&) {}
        if (accepted < 6) return {};
    }
    if (!system.rank()) return {};
    const auto weights = system.solution();
    ids terms;
    for (std::size_t j = 0; j < weights.size(); ++j)
        if (weights[j] != 0) terms.push_back(a.mul({a.exact(weights[j]),roots[2+j]}));
    const Id correction = a.add(std::move(terms));
    const Id result = a.add({roots[1], correction});
    const auto controls = pole_fit::model_points(a, m, roots, {911, 923}, true);
    if (controls.empty()) return {};
    for (const auto& point : controls) {
        unsigned accepted = 0;
        for (unsigned j = 0; j < 32 && accepted < 4; ++j) try {
            if (!equal_at_external_point(a, {{roots.front(),result}}, 51355+j, point)) return {};
            ++accepted;
        } catch (const residue_singular&) {}
        if (accepted < 4) return {};
    }
    if (open) std::copy_n(weights.begin(), open->size(), open->begin());
    return amp_expression(a, correction, names);
}

// The all-massive quartets occur as ordinary model vertices. A quartet
// with a massless leg needs its external polarization or the attached
// current. Determine the contact in the original cubic slot order and
// contract it once per bridge, even when both helicities are represented.
contact_weights select_open_contacts(const matched_vertices& blocks, const plan& tree) {
    contact_weights selected;
    if (blocks.open_contacts.empty()) return selected;
    const auto& m = blocks.vertices;
    const auto& t = tree.terms.front();
    for (std::size_t j = 0; j < t.edges.size(); ++j) {
        const auto& edge = t.edges[j];
        const auto& carrier = m.particle(edge.particle_a);
        if (carrier.mass == "0" || carrier.spin2 != 2) continue;
        for (const auto& assignment : tree.terms) {
            legs slots;
            for (auto endpoint : {edge.a, edge.b}) {
                const auto& v = assignment.vertices.at(endpoint);
                const auto& row = m.vertices()[v.row];
                if (v.slots.size() != 3) break;
                for (unsigned k = 0; k < 3; ++k)
                    if (v.slots[k] != -int(j+1) && m.particle(row.legs[k]).spin2 == 2)
                        slots.push_back(row.legs[k]);
            }
            if (slots.size() != 4) continue;
            // Interchanging one pair of ports interchanges the two cross
            // contractions. Interchanging both leaves the basis unchanged.
            const bool swap_cross = blocks.charged_first &&
                ((m.particle(slots[0]).name==carrier.name) !=
                 (m.particle(slots[2]).name==carrier.name));
            std::sort(slots.begin(), slots.end());
            const auto match = blocks.open_contacts.find(slots);
            if (match == blocks.open_contacts.end()) continue;
            auto weights = match->second;
            if (swap_cross) std::swap(weights[1],weights[2]);
            const auto existing = selected.emplace(j,weights);
            if (!existing.second && existing.first->second != weights)
                throw std::invalid_argument("Incompatible open helicity continuations");
        }
    }
    return selected;
}
} // namespace

std::optional<matched_vertices> match_vector_blocks(const model& m, const model& lower,
                                                     std::vector<legs>* selected) {
    if (selected) selected->clear();
    if (m.is_feynman() || lower.is_feynman() || m.parameter_scope() != lower.parameter_scope()) return {};
    if (std::any_of(m.vertices().begin(), m.vertices().end(),
                    [](const auto& v) { return v.legs.size() > 4; })) return {};
    matched_vertices result{m, 0, {}, {}};
    std::set<legs> seen;
    for (const auto& row : lower.vertices()) {
        if (row.legs.size() != 4 || row.pending_constructive_derivation) continue;
        const auto& first=m.particle(row.legs.front());
        if (first.color==8 && first.mass=="0" && first.spin2==2) {
            if (!result.adjoint_contacts.count(first.name)) {
                if (auto coefficient=match_adjoint(m,lower,row.legs)) {
                    result.adjoint_contacts.emplace(first.name,*coefficient);
                    if (selected) selected->push_back(row.legs);
                    ++result.corrections;
                }
            }
            continue;
        }
        unsigned vectors = 0, light = 0;
        bool supported = true;
        for (const auto& leg : row.legs) {
            const auto& p = m.particle(leg);
            if (p.color != 1 || (p.spin2 != 0 && p.spin2 != 2)) supported = false;
            light += p.mass == "0";
            vectors += p.spin2 == 2;
        }
        if (!supported || (vectors != 0 && vectors != 2 && vectors != 4) ||
            (light && vectors && (vectors != 4 || light > 2))) continue;
        // Like-helicity polarizations of a single massless species
        // do not resolve an additional independent contact.
        if (selected && vectors == 4 && light == 2) {
            legs massless;
            for (const auto& leg : row.legs)
                if (m.particle(leg).mass == "0") massless.push_back(leg);
            if (massless[0] == massless[1] && m.antiparticle(massless[0]) != massless[0]) continue;
        }
        legs key = row.legs;
        std::sort(key.begin(), key.end());
        if (!seen.insert(key).second) return {};
        std::array<mpq_class,3> coefficients;
        auto local = match_block(m, lower, row.legs, light && vectors ? &coefficients : nullptr);
        if (!local || local->str() == "0") continue;
        if (light && vectors) result.open_contacts.emplace(key, coefficients);
        else result.vertices = add_local_remainder(result.vertices, row.legs, *local);
        if (selected) selected->push_back(row.legs);
        ++result.corrections;
    }
    if (!result.corrections && !selected) return {};
    return result;
}

static amp_expression sew_trees(const matched_vertices& blocks, const legs& p, std::size_t& tree_count,
                                sewing_reuse_report* reuse) {
    const model& m = blocks.vertices;
    if (m.is_feynman() || p.size() < 4)
        throw std::invalid_argument("Expected a matched constructive model and four or more legs");
    auto plans = spinor_tree_plans(m, p);
    if (reuse) {
        if (auto mhv = sew_adjoint_mhv(blocks, p)) {
            tree_count = std::count_if(plans.begin(),plans.end(),[](const plan& t){return !t.terms.empty();});
            reuse->inputs = tree_count;
            return *mhv;
        }
    }
    const auto selected = reuse ? adjoint_frame::select(blocks,p,plans) : std::nullopt;
    const auto* frame = selected ? &*selected : nullptr;
    Algebra destination;
    auto names = set_masses(destination, m, p);
    ids terms;
    tree_count = 0;
    // Share an interning arena only for the duration of a bounded batch.
    // The reference path retains its original per-tree arena.
    const std::size_t limit = 512;
    // For bosonic tensors the same massive spin can occur in both a
    // projector and its spectators. Expose the individual products so
    // SPINAS can factor the spin axes shared by different projections.
    const bool bosonic = std::none_of(p.begin(), p.end(), [&](const auto& leg) {
        return m.particle(leg).spin2 % 2 != 0;
    });
    // Gathering both ends of a later cut reduces projector work, but can
    // also tie together spin axes that the numerical evaluator can handle
    // separately. Keep the original order for small external spin sums.
    // This is an estimate of the work over the complete helicity family.
    constexpr std::size_t wide_sum = 96;
    std::size_t states = 1;
    for (const auto& leg : p) {
        const auto& part = m.particle(leg);
        if (!part.spin2) continue;
        if (part.mass == "0" && part.spin2 == 1 && (part.auxiliary == "L" || part.auxiliary == "R"))
            continue;
        states *= part.mass == "0" ? 2 : part.spin2 + 1;
        if (states >= wide_sum) break;
    }
    auto emit = [&](Algebra& arena, Id value) {
        if (value == arena.integer(0))
            return;
        const amp_expression term(arena, value, names);
        terms.push_back(validation_detail::import_expression(destination, term));
    };
    for (std::size_t first = 0; first < plans.size(); first += limit) {
        Algebra shared(&m.algebra());
        set_masses(shared, m, p);
        std::optional<sewing_batch> batch;
        if (reuse)
            batch.emplace(shared, *reuse, bosonic, states >= wide_sum);
        for (auto i = first; i < std::min(plans.size(), first + limit); ++i) {
            const auto& tree = plans[i];
            if (tree.terms.empty())
                continue;
            Algebra scratch(&m.algebra());
            set_masses(scratch, m, p);
            auto contacts = select_open_contacts(blocks, tree);
            std::optional<Id> junction;
            // An adjoint helicity sum can carry different signed orientations
            // of the same color tensor. Sew its physical current before splitting.
            for (const auto& [species, contact] : blocks.adjoint_contacts) {
                junction = sew_adjoint_tree(scratch, m, p, tree, species, contact, frame, contacts);
                if (junction)
                    break;
            }
            // Some models do not supply the full internal helicity sum.
            // A missing current invalidates the common frame for ALL terms.
            if (frame && !junction) {
                const auto& species = blocks.adjoint_contacts.begin()->first;
                const auto& vertices = tree.terms.front().vertices;
                if (std::any_of(vertices.begin(),vertices.end(),[&](const auto& v) {
                        const auto& legs = m.vertices()[v.row].legs;
                        return std::all_of(legs.begin(),legs.end(),[&](const auto& leg) {
                            return m.particle(leg).name == species;
                        });
                    })) {
                    *reuse = {};
                    auto ordinary = sew_trees(blocks,p,tree_count,nullptr);
                    reuse->inputs = tree_count;
                    return ordinary;
                }
            }
            if (junction) {
                ++tree_count;
                emit(scratch, *junction);
                continue;
            }
            std::vector<plan> group{tree};
            resolve_diagram_colors(group, m, p);
            for (auto& separated : group) {
                ++tree_count;
                const bool share = p.size() > 4 && batch && shareable_tree(shared, m, p, separated);
                // Calibrating and attaching a contact must use the same
                // continuation of its three-vector spinor current.
                const auto value = p.size() == 4 ? sew_four_point_current(scratch, m, p, separated)
                                 : share ? sew_into_batch(shared, m, p, separated, *batch, frame)
                                         : sew(scratch, m, p, separated, false, true, true, true, true, false, frame);
                auto& arena = share ? shared : scratch;
                // A color split can separate the helicity assignments used
                // for matching. In that case select on the individual term.
                if (group.size() > 1) contacts = select_open_contacts(blocks, separated);
                emit(arena, contacts.empty() ? value :
                    arena.add({value, matched_vector_contacts(arena, m, p, separated, contacts)}));
            }
        }
        if (batch)
            emit(shared, batch->finish());
    }
    if (reuse)
        reuse->inputs = tree_count;
    const Id sum = destination.add(std::move(terms));
    return amp_expression(destination, frame ? frame->finish(destination,sum) : sum, names);
}

amp_expression sew_matched_trees_explicit(const matched_vertices& blocks, const legs& p, std::size_t& count) {
    return sew_trees(blocks, p, count, nullptr);
}

amp_expression sew_matched_trees(const matched_vertices& blocks, const legs& p, std::size_t& count,
                                 sewing_reuse_report* reuse) {
    sewing_reuse_report report;
    auto result = sew_trees(blocks, p, count, &report);
    if (reuse)
        *reuse = report;
    return result;
}

amp_expression sew_matched_trees(const matched_vertices& blocks, const legs& p, std::size_t& count) {
    return sew_matched_trees(blocks, p, count, nullptr);
}
} // namespace hepcat::generation
