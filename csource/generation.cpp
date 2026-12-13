#include "amplitude.hpp"
#include "sewing_model.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "generation_current.hpp"
#include "generation_feynman.hpp"
#include "native_fit.hpp"
#include "permutation_sum.hpp"

#include <algorithm>
#include <numeric>
#include <thread>

namespace hepcat {

namespace {
// Use the placement of external legs on a representative's vertices to
// propose a permutation within each external species. Exact raw-expression
// equality and the mapped numerator shells decide whether it may be reused.
std::vector<int> diagram_order(const generation::term& term, const std::vector<std::string>& particles) {
    std::map<std::string,std::vector<int>> by_species;
    for (const auto& vertex : term.vertices)
        for (int slot : vertex.slots)
            if (slot > 0) by_species[particles.at(slot-1)].push_back(slot);
    std::vector<int> order;
    for (const auto& entry : by_species)
        order.insert(order.end(), entry.second.begin(), entry.second.end());
    return order;
}
using shell_signature = std::vector<std::pair<std::vector<int>,std::string>>;
shell_signature diagram_shells(const std::vector<numerator_shell>& shells, const std::vector<int>& order) {
    std::vector<int> inverse(order.size()+1);
    for (std::size_t i = 0; i < order.size(); ++i) inverse.at(order[i]) = i+1;
    shell_signature key;
    for (const auto& shell : shells) {
        auto mapped = shell.legs;
        for (int& leg : mapped) leg = inverse.at(leg);
        std::sort(mapped.begin(), mapped.end());
        key.emplace_back(std::move(mapped), shell.mass);
    }
    std::sort(key.begin(), key.end());
    return key;
}
struct prepared_diagram {
    std::vector<int> order;
    amp_expression original, prepared;
};
} // namespace

amplitude::amplitude(std::vector<std::string> particles, model vertices, generation_references references)
    : particles_(std::move(particles)), vertices_model_(std::move(vertices)), references_(references) {
    if (particles_.size() < 3)
        throw std::invalid_argument("native tree generation requires at least three external legs");
    for (const auto& name : particles_) {
        auto vertex_name =
            vertices_model_->is_feynman() ? generation::feynman_external(*vertices_model_, name) : name;
        masses_.push_back(vertices_model_->particle(vertex_name).mass);
    }
    // A full flagged catalog alone provides both a restricted construction
    // view and the independent, complete table of residue targets.
    if (vertices_model_->has_sewing_flags()) {
        channels_model_ = *vertices_model_;
        sewing_model_ = channels_model_->matched_sewing_inputs();
        vertices_model_ = sewing_model_->blocks.vertices;
    }
}
amplitude::amplitude(std::vector<std::string> particles, model vertices, model channels,
                     generation_references references)
    : amplitude(std::move(particles), std::move(vertices), references) {
    // A second flagged table must refer to the same catalog. In particular
    // do not silently match one theory and test the cuts of another.
    if (sewing_model_ && channels_model_ && channels.has_sewing_flags())
        sewing_model_ = channels_model_->matched_sewing_inputs(&channels);
    if (vertices_model_->is_sewing_cubic() || vertices_model_->is_sewing_four_point() ||
        channels.is_sewing_cubic() || channels.is_sewing_four_point()) {
        if (!vertices_model_->is_sewing_cubic() || !channels.is_sewing_four_point())
            throw std::invalid_argument("Supply the matching cubic and four-point sewing files in that order");
        sewing_model_ = std::make_shared<sewing_model>(make_sewing_model(*vertices_model_, channels));
        vertices_model_ = sewing_model_->blocks.vertices;
    } else {
        attach_channels(std::move(channels));
    }
}

amplitude::amplitude(std::vector<std::string> particles, const sewing_model& inputs,
                     std::optional<model> lower, generation_references references)
    : amplitude(std::move(particles), inputs.blocks.vertices, references) {
    sewing_model_ = std::make_shared<sewing_model>(inputs);
    if (lower) {
        if (lower->is_sewing_cubic() || lower->is_sewing_four_point() ||
            lower->parameter_scope() != vertices_model_->parameter_scope())
            throw std::invalid_argument("Use a compatible lower-point catalog in the same parameter scope");
        attach_channels(std::move(*lower));
    } else if (!inputs.four_point.is_sewing_four_point()) {
        attach_channels(inputs.four_point);
    }
}

void amplitude::attach_channels(model channels) {
    if (channels.is_feynman())
        throw std::invalid_argument("factorization requires complete on-shell amplitudes from ampsN.mdl");
    for (std::size_t i = 0; i < particles_.size(); ++i) {
        const auto& name = particles_[i];
        auto vertex_name =
            vertices_model_->is_feynman() ? generation::feynman_external(*vertices_model_, name) : name;
        const auto& v = vertices_model_->particle(vertex_name);
        const auto& c = channels.particle(name);
        if (v.mass != c.mass || v.spin2 != c.spin2 || v.color != c.color ||
            (!vertices_model_->is_feynman() &&
             vertices_model_->antiparticle(name) != channels.antiparticle(name)))
            throw std::invalid_argument("incompatible particle definitions between generation models for " +
                                        name +
                                        "; independent Feynman diagrams can use the vertex-only constructor");
    }
    channels_model_ = std::move(channels);
}

amplitude::amplitude(std::vector<std::string> particles, model vertices, model channels,
                     model feynman, generation_references references)
    : amplitude(std::move(particles), std::move(vertices), std::move(channels), references) {
    set_feynman_model(std::move(feynman));
}

amplitude& amplitude::set_feynman_model(model rules) {
    if (!vertices_model_ || vertices_model_->is_feynman() || !rules.is_feynman())
        throw std::invalid_argument("attach a CalcHEP Feynman model to a constructive process");
    for (const auto& name : particles_) {
        const auto& v = vertices_model_->particle(name);
        const auto mapped = generation::feynman_external(rules, name);
        const auto conjugate = generation::feynman_external(rules, vertices_model_->antiparticle(name));
        const auto& f = rules.particle(mapped);
        const bool opposite_orientation = f.name != f.antiname && (name == v.name) != (mapped == f.name);
        const bool chiral_fermion = v.spin2 == 1 && v.mass == "0";
        if (v.spin2 != f.spin2 || v.color != f.color || (v.mass == "0") != (f.mass == "0") ||
            rules.antiparticle(mapped) != conjugate || opposite_orientation ||
            (v.pdg && f.pdg && v.pdg != f.pdg) || (chiral_fermion && v.auxiliary != f.auxiliary))
            throw std::invalid_argument("incompatible Feynman particle definition for " + name);
    }
    feynman_model_ = std::move(rules);
    construction_.reset();
    feynman_rows_.clear();
    feynman_generated_ = false;
    return *this;
}

amplitude& amplitude::generate_diagrams(std::size_t workers) {
    return generate_rows(true, false, false, workers);
}
amplitude& amplitude::generate_factorization_products(std::size_t workers) {
    return generate_rows(false, true, false, workers);
}
amplitude& amplitude::generate_feynman_diagrams(std::size_t workers) {
    return generate_rows(false, false, true, workers);
}
amplitude& amplitude::generate(std::size_t workers) {
    return generate_rows(true, channels_model_.has_value(), feynman_model_.has_value(), workers);
}

// Return the lower-channel topology to the initial block-sewing pass. The signed
// residues and the off-shell blocks still use separate spin contractions.
std::vector<generation::plan> amplitude::generate_sewing_products(std::size_t workers) {
    if (particles_.size() < 5) {
        generate_factorization_products(workers);
        return {};
    }
    auto plans = generation::channel_plans(*channels_model_, particles_);
    generate_rows(false, true, false, workers, true, false, &plans);
    return plans;
}

amplitude& amplitude::generate_rows(bool diagrams, bool products, bool feynman, std::size_t workers,
                                    bool search, bool resolve_emission,
                                    const std::vector<generation::plan>* channel_plans) {
    if (!vertices_model_) throw std::logic_error("supply particles and a model to generate amplitude rows");
    if (products && !channels_model_)
        throw std::logic_error("supply a factorization model to generate channels");
    if (feynman && !feynman_model_) throw std::logic_error("attach a Feynman model first");
    feynman = feynman && !feynman_generated_;
    diagrams = diagrams && !diagrams_generated_;
    products = products && !channels_generated_;
    if (!diagrams && !products && !feynman) {
        last_workers_ = 0;
        return *this;
    }
    auto dp =
        diagrams ? generation::diagram_plans(*vertices_model_, particles_) : std::vector<generation::plan>{};
    if (diagrams && !vertices_model_->is_feynman())
        generation::resolve_diagram_colors(dp, *vertices_model_, particles_);
    std::vector<generation::plan> local_channels;
    if (products && !channel_plans) local_channels = generation::channel_plans(*channels_model_, particles_);
    const auto& cp = products && channel_plans ? *channel_plans : local_channels;
    auto fp = feynman ? generation::diagram_plans(*feynman_model_, particles_) : std::vector<generation::plan>{};
    const auto first_feynman = dp.size() + cp.size();
    std::vector<std::string> feynman_masses;
    if (feynman)
        for (const auto& name : particles_)
            feynman_masses.push_back(feynman_model_->particle(generation::feynman_external(*feynman_model_, name)).mass);
    std::vector<std::optional<amplitude_item>> generated(first_feynman + fp.size());
    const auto count = generated.size();
    const auto threads =
        std::min(count, workers ? workers : std::max<std::size_t>(1, std::thread::hardware_concurrency()));
    // Largest lower amplitudes first. Output slots retain planner order.
    std::vector<std::size_t> order(count), costs(count);
    std::iota(order.begin(), order.end(), 0);
    auto visit = [&](std::size_t i, auto f) {
        if (i < dp.size()) return f(*vertices_model_, dp[i], false);
        if (i < first_feynman) return f(*channels_model_, cp[i - dp.size()], true);
        return f(*feynman_model_, fp[i - first_feynman], false);
    };
    if (threads > 1) {
        for (auto i : order)
            visit(i, [&](const model& m, const generation::plan& p, bool) {
                for (const auto& t : p.terms)
                    for (const auto& v : t.vertices)
                        costs[i] += m.algebra().cost(m.vertices()[v.row].expression);
            });
        std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return costs[a] > costs[b]; });
    }
    auto make_shells = [&](const model& m, const generation::plan& p, bool channel) {
        std::vector<numerator_shell> shells;
        if (!m.is_feynman())
            for (const auto& edge : p.terms.front().edges) {
                auto cut = edge.legs;
                if (!channel && !std::binary_search(cut.begin(), cut.end(), 1)) {
                    cut.clear();
                    for (int k = 1; k <= static_cast<int>(particles_.size()); ++k)
                        if (!std::binary_search(edge.legs.begin(), edge.legs.end(), k))
                            cut.push_back(k);
                }
                shells.push_back({std::move(cut), m.particle(edge.particle_a).mass});
            }
        return shells;
    };
    // For small collections a direct reduction avoids the cost of transporting
    // and comparing two expressions. Channel targets keep their own reduction.
    const bool reuse = dp.size() >= 256 && !vertices_model_->is_feynman();
    std::optional<amp_expression> diagram_storage;
    std::vector<std::size_t> leader, first_wave;
    std::vector<std::optional<prepared_diagram>> exemplars;
    if (reuse) {
        diagram_storage.emplace("0", masses_);
        leader.resize(dp.size());
        exemplars.resize(dp.size());
        std::map<shell_signature,std::size_t> first;
        // Choose the first labeled plan deterministically, independently of
        // worker count. An unsupported permutation falls back to normal reduction.
        for (std::size_t i = 0; i < dp.size(); ++i) {
            if (dp[i].terms.empty()) throw std::logic_error("empty diagram plan");
            auto slots = diagram_order(dp[i].terms.front(), particles_);
            auto key = diagram_shells(make_shells(*vertices_model_, dp[i], false), slots);
            leader[i] = first.try_emplace(std::move(key), i).first->second;
        }
        auto leaders = [&](std::size_t i) { return i < dp.size() && leader[i] == i; };
        auto boundary = std::stable_partition(order.begin(), order.end(), leaders);
        first_wave.assign(order.begin(), boundary);
        order.erase(order.begin(), boundary);
    }
    auto prepare = [&](std::size_t i) {
        visit(i, [&](const model& m, const generation::plan& p, bool channel) {
            try {
                if (p.terms.empty()) throw std::logic_error("empty diagram or channel plan");
                Algebra tree(&m.algebra());
                auto root = m.is_feynman() ? generation::sew_feynman(tree, m, particles_, p)
                                           : generation::sew(tree, m, particles_, p, channel,
                                                             references_ != generation_references::keep,
                                                             references_ == generation_references::physical, resolve_emission);
                if (channel && root == tree.integer(0)) return;
                auto shells = make_shells(m, p, channel);
                amplitude_item item("0", i >= first_feynman ? feynman_masses : masses_, std::move(shells));
                if (m.is_feynman())
                    item.expression.set_from(tree, root);
                else if (reuse && i < dp.size()) {
                    auto slots = diagram_order(p.terms.front(), particles_);
                    const auto& sample = exemplars[leader[i]];
                    bool matched = false;
                    if (sample) {
                        tree.setKinematics(item.expression.import_masses(tree), {});
                        auto transport = [&](const amp_expression& source, bool rest = false) {
                            return permute_current(tree, source.import_into(tree, rest), sample->order, slots);
                        };
                        auto raw = transport(sample->original);
                        auto target = permute_current(tree, root, {}, {});
                        if (raw && target) {
                            int sign = 0;
                            if (*raw == *target) sign = 1;
                            else if (tree.mul({tree.integer(-1), *raw}) == *target) sign = -1;
                            if (sign) {
                                auto prepared = transport(sample->prepared), rest = transport(sample->prepared, true);
                                if (prepared && rest) {
                                    auto signed_value = [&](Id v) { return tree.mul({tree.integer(sign),v}); };
                                    item.expression.set_prepared_from(tree, signed_value(*prepared),
                                        *rest == tree.integer(0) ? std::nullopt : std::optional{signed_value(*rest)});
                                    matched = true;
                                }
                            }
                        }
                    }
                    if (!matched) {
                        item.expression.reduce_from(tree, root, root, search);
                        if (leader[i] == i)
                            exemplars[i].emplace(prepared_diagram{
                                std::move(slots), amp_expression(tree, root, masses_), item.expression});
                    }
                } else if (channel && tree.cost(root) > 1000000 && tree.size() - m.algebra().size() > 60000) {
                    // Very large sewn targets already contain their full off-cut
                    // continuation. Keep that exact expression when searching
                    // polynomial bases would duplicate a large expanded orbit.
                    item.expression.set_prepared_from(tree, root, std::nullopt);
                    item.expression.pack_prepared_storage();
                } else
                    item.expression.reduce_from(tree, root, root, search);
                if (diagram_storage && i < dp.size()) item.expression.share_prepared_storage(*diagram_storage);
                item.reduced_ = true;
                item.generated_ = true;
                generated[i] = std::move(item);
            } catch (const std::exception& e) {
                const auto label = channel ? "factorization channel " : (m.is_feynman() ? "Feynman diagram " : "diagram ");
                const auto offset = i >= first_feynman ? first_feynman : (channel ? dp.size() : 0);
                throw std::runtime_error(std::string(label) + std::to_string(i - offset + 1) + ": " + e.what());
            }
        });
    };
    auto prepare_wave = [&](const std::vector<std::size_t>& indices) {
        if (!indices.empty())
            fit_detail::parallel_indices(indices.size(), std::min(threads, indices.size()),
                [&](std::size_t j) { prepare(indices[j]); });
    };
    prepare_wave(first_wave);
    prepare_wave(order);
    // Reserve both before publishing either one, including on retry after an
    // allocation or worker failure. Hand-added rows retain their positions.
    diagrams_.reserve(diagrams_.size() + dp.size());
    products_.reserve(products_.size() + cp.size());
    feynman_rows_.reserve(feynman_rows_.size() + fp.size());
    for (std::size_t i = 0; i < count; ++i) {
        if (!generated[i]) continue;
        auto& rows = i < dp.size() ? diagrams_ : (i < first_feynman ? products_ : feynman_rows_);
        rows.push_back(std::move(*generated[i]));
    }
    construction_.reset();
    diagrams_generated_ |= diagrams;
    channels_generated_ |= products;
    feynman_generated_ |= feynman;
    if (diagrams || products) {
        completed_.reset();
        high_energy_result_.reset();
        before_final_reduction_.reset();
    }
    last_workers_ = threads;
    return *this;
}
} // namespace hepcat
