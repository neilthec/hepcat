// Reuse the native exporter's crossing, parameter, color and spin conventions.
// Build one arithmetic tape per physical massless helicity and a shared set
// of kinematic leaves for the whole family.
struct graph_builder {
    using word = graph_detail::index;
    using bits = graph_detail::bits;
    using op = graph_detail::function;
    using kind = graph_detail::kind;
    using scalar = graph_detail::scalar;
    using data = graph_detail::graph_data;
    using unsupported = graph_detail::unsupported;
    plan& p;
    bool automatic;
    data g;
    std::map<std::string, word> parameters;
    std::map<ints, word> momentum_ids;
    std::vector<bits> columns;
    bits all = 0;

    static graph_detail::number number(const color_constant& c) {
        return {std::stold(c.real().get_num().get_str()), std::stold(c.imag().get_num().get_str()),
                std::stold(c.real().get_den().get_str()), std::stold(c.imag().get_den().get_str())};
    }
    word push(scalar z) {
        g.constants.push_back(z);
        return word(g.constants.size() - 1);
    }
    word parameter(const std::string& name) {
        if (auto i = parameters.find(name); i != parameters.end())
            return i->second;
        p.parameter(name);
        for (const auto& f : p.m.functions())
            if (f.name == name)
                return parameters[name] = constant(p.m.algebra(), f.definition);
        auto& names = p.project.parameter_names;
        auto i = std::find(names.begin(), names.end(), name);
        if (i == names.end())
            throw unsupported("Unresolved numerical parameter " + name);
        return parameters[name] = push({op::parameter, word(i - names.begin())});
    }
    word constant(const Algebra& a, Id id) {
        mpq_class q;
        if (a.number(id, q))
            return push({op::literal, 0, 0, number(color_constant(q))});
        const auto& n = a.node(id);
        auto h = head(n);
        if (h == "ModelParameter")
            return parameter(string_value(a.node(n.args.at(0)).head));
        if (h == "I")
            return push({op::literal, 0, 0, {0, 1}});
        if (h == "Pi")
            return push({op::pi});
        if (h == "Complex" && n.args.size() == 2) {
            mpq_class re, im;
            if (a.number(n.args[0], re) && a.number(n.args[1], im))
                return push({op::literal, 0, 0, number(color_constant(re, im))});
        }
        if (!n.compound && p.known.count(h))
            return parameter(h);
        if (h == "Plus" || h == "Times") {
            auto x = constant(a, n.args.at(0));
            for (size_t i = 1; i < n.args.size(); ++i)
                x = push({h == "Plus" ? op::add : op::multiply, x, constant(a, n.args[i])});
            return x;
        }
        if (h == "Power" && n.args.size() == 2)
            return push({op::power, constant(a, n.args[0]), constant(a, n.args[1])});
        static const std::map<std::string, op> unary{{"Sqrt", op::root},       {"Conjugate", op::conjugate},
                                                     {"Abs", op::absolute},    {"Re", op::real},
                                                     {"Im", op::imaginary},    {"Sin", op::sine},
                                                     {"Cos", op::cosine},      {"Tan", op::tangent},
                                                     {"Exp", op::exponential}, {"Log", op::logarithm}};
        if (auto i = unary.find(h); i != unary.end() && n.args.size() == 1)
            return push({i->second, constant(a, n.args[0])});
        throw unsupported("Unsupported numerical graph operand " + h);
    }
    graph_builder(plan& p, const strings& names, const spinas_export_options& opt)
        : p(p), automatic(opt.numerical_method == NumericalMethod::Automatic) {
        g.dimensions = p.project.color_dimensions;
        g.beam1 = p.project.incoming[0];
        g.beam2 = p.project.incoming[1];
        g.normalization = p.project.normalization;
        g.stable = p.stable_radiation;
        g.spin_budget = std::min<std::size_t>(opt.max_spin_coefficients, 1u << 26);
        push({op::literal}); // zero mass or width
        for (size_t i = 0; i < names.size(); ++i) {
            int r = p.legs[i].massive ? p.project.spin2[i] : 0;
            if (r < 0 || r > 63 || (all >> (63 - r)))
                throw unsupported("Too many massive spinor columns");
            bits mask = ((bits(1) << r) - 1) * (all + 1);
            columns.push_back(mask);
            all |= mask;
            g.ranks.push_back(r);
            if (!p.legs[i].massive) {
                g.mass.push_back(0);
                continue;
            }
            const auto& key = p.m.particle(names[i]).mass;
            auto it =
                std::find_if(p.known.begin(), p.known.end(), [&](auto& x) { return x.second.first == key; });
            if (it == p.known.end())
                throw unsupported("Unresolved external mass");
            g.mass.push_back(parameter(it->first));
        }
    }
    void colors(Algebra& a, const std::vector<Id>& tensors) {
        const size_t n = tensors.size();
        g.basis = n;
        color_gram gram(n, std::vector<color_constant>(n));
        if (!emit_color_lines(a, g.dimensions, tensors, gram, &g)) {
            validation_detail::fundamental_color_projections projection(a, g.dimensions);
            auto x = projection.components(tensors);
            g.profiles.assign(x.assignment_component.begin(), x.assignment_component.end());
            chart_detail::Parameters values(a, 0);
            for (size_t k = 0; k < x.components.size(); ++k) {
                std::vector<color_constant> w;
                for (auto id : x.components[k]) {
                    const auto& c = values.value(id).c;
                    if (c[1] || c[3])
                        throw unsupported("Irrational color projection");
                    w.emplace_back(c[0], c[2]);
                    g.weights.push_back(number(w.back()));
                }
                for (size_t i = 0; i < n; ++i)
                    for (size_t j = i; j < n; ++j)
                        gram[i][j] += x.summed_metric[k] * std::conj(w[i]) * w[j];
            }
        }
        g.metric.resize(n * n);
        for (size_t i = 0; i < n; ++i) {
            const auto pivot = gram[i][i].real();
            if (pivot <= 0 || gram[i][i].imag() != 0)
                throw std::logic_error("Nonpositive color metric");
            g.metric[i * n + i] = number(gram[i][i]);
            for (size_t j = i + 1; j < n; ++j) {
                if (gram[i][j] == color_constant{})
                    continue;
                const color_constant m = gram[i][j] / pivot;
                g.metric[i * n + j] = number(m);
                for (size_t k = j; k < n; ++k)
                    gram[j][k] -= std::conj(m) * gram[i][k];
            }
        }
    }
    // Each term carries its ordered occurrence within the symmetric external
    // spin tensor. Reusing a node with different columns would corrupt spin 1.
    void component(Algebra& a, const std::vector<Id>& roots, const ints& perm, int sign, const ints& target) {
        compiler gen{a, p, perm, false, {}, {}};
        graph_detail::row row;
        row.helicities = target;
        row.permutation = perm;
        row.sign = sign;
        graph_detail::tape_builder b;
        using key = std::tuple<kind, word, word, word, bits, bits>;
        std::map<key, word> input_ids;
        auto leaf = [&](graph_detail::input v) {
            auto [it, fresh] =
                input_ids.emplace(key{v.op, v.x, v.y, v.z, v.left, v.right}, row.inputs.size());
            if (fresh)
                row.inputs.push_back(v);
            return b.input(it->second, v.left | v.right);
        };
        auto momentum = [&](const std::vector<Id>& args, bool propagator = false) {
            std::vector<mpq_class> weights(perm.size());
            for (auto id : args)
                gen.momentum(id, weights);
            if (propagator)
                gen.shorten_propagator(weights);
            ints labels;
            for (int i = 0; i < int(perm.size()); ++i) {
                const auto& w = weights[i];
                if (w.get_den() != 1 || abs(w) > 32)
                    throw unsupported("Nonintegral or large momentum weight");
                for (int j = 0; j < abs(w); ++j)
                    labels.push_back(w < 0 ? -i - 1 : i + 1);
            }
            auto [it, fresh] = momentum_ids.emplace(labels, g.momenta.size());
            if (fresh)
                g.momenta.push_back(std::move(labels));
            return it->second;
        };
        std::map<Id, word> chains, traces, scalars;
        auto value = [&](Id id) {
            auto [it, fresh] = scalars.try_emplace(id);
            if (fresh)
                it->second = head(a.node(id)) == "Mass" ? g.mass.at(gen.mapped(a.node(id).args.at(0)))
                                                        : constant(a, id);
            return it->second;
        };
        bits used = 0;
        auto take = [&](int leg) -> bits {
            const auto available = columns.at(leg) & ~used;
            if (!available && p.legs.at(leg).massive)
                throw std::invalid_argument("Excess massive spin degree");
            const bits bit = available & -available;
            used |= bit;
            return bit;
        };
        std::unordered_map<Id, std::map<bits, std::pair<word, bits>>> cache;
        std::function<word(Id)> emit;
        auto raw = [&](Id id) -> word {
            const auto& n = a.node(id);
            auto h = head(n);
            if (h == "Plus" || h == "Times") {
                const auto start = used;
                std::optional<bits> degree;
                std::vector<word> children;
                children.reserve(n.args.size());
                for (auto child : n.args) {
                    if (h == "Plus")
                        used = start;
                    children.push_back(emit(child));
                    if (h == "Plus" && degree && *degree != used)
                        throw std::invalid_argument("Inconsistent spin weights in sum");
                    degree = used;
                }
                return h == "Plus" ? b.add(children) : b.multiply(children);
            }
            if (h == "Power" && n.args.size() == 2) {
                mpq_class q;
                if (a.number(n.args[1], q) && q.get_den() == 1 && abs(q) <= 2147483647) {
                    int exponent = int(q.get_num().get_si());
                    const bits start = used;
                    auto base = emit(n.args[0]);
                    if (start == used)
                        return b.power(base, exponent);
                    if (exponent <= 0 || exponent > 63)
                        throw std::invalid_argument("Nonpolynomial massive spin tensor");
                    for (int i = 1; i < exponent; ++i)
                        base = b.multiply(base, emit(n.args[0]));
                    return base;
                }
            }
            if (h == "Conjugate" && n.args.size() == 1)
                return b.conjugate(emit(n.args[0]));
            if (h == "SpinorChain") {
                if (n.args.size() < 2)
                    throw std::invalid_argument("Incomplete spinor chain");
                const auto l = gen.end(n.args.front()), r = gen.end(n.args.back());
                auto [it, fresh] = chains.emplace(id, g.chains.size());
                if (fresh) {
                    bool minus =
                        (l.angle && !incoming(p.project, l.leg)) != (r.angle && !incoming(p.project, r.leg));
                    graph_detail::chain c{
                        {word(l.leg), l.angle, l.upper}, {word(r.leg), r.angle, r.upper}, minus, {}};
                    for (size_t j = 1; j + 1 < n.args.size(); ++j)
                        c.insertions.push_back(momentum({n.args[j]}));
                    g.chains.push_back(std::move(c));
                }
                return leaf({kind::chain, it->second, 0, 0, take(l.leg), take(r.leg)});
            }
            if (h == "SpinorTrace") {
                auto [it, fresh] = traces.emplace(id, g.traces.size());
                if (fresh) {
                    std::vector<word> v;
                    for (auto child : n.args)
                        v.push_back(momentum({child}));
                    g.traces.push_back(std::move(v));
                }
                return leaf({kind::trace, it->second});
            }
            if (h == "MomProd" && n.args.size() == 2)
                return leaf({kind::dot, momentum({n.args[0]}), momentum({n.args[1]})});
            if (h == "Mandelstahm") {
                auto i = momentum(n.args);
                return leaf({kind::dot, i, i});
            }
            if (h == "PropDen" && (n.args.size() == 2 || n.args.size() == 3)) {
                const auto m = value(n.args[1]);
                word width = 0;
                if (n.args.size() == 3)
                    width = value(n.args[2]);
                else if (head(a.node(n.args[1])) == "ModelParameter") {
                    auto name = string_value(a.node(a.node(n.args[1]).args.at(0)).head);
                    if (p.ambiguous_widths.count(name))
                        throw std::invalid_argument("Ambiguous particle width for " + name);
                    auto w = p.width_by_mass.find(name);
                    if (w != p.width_by_mass.end() && !w->second.empty())
                        width = parameter(w->second);
                }
                return leaf({kind::propagator, momentum({n.args[0]}, true), m, width});
            }
            return leaf({kind::constant, value(id)});
        };
        emit = [&](Id id) {
            auto& uses = cache[id];
            const auto start = used;
            if (auto it = uses.find(start); it != uses.end()) {
                used = it->second.second;
                return it->second.first;
            }
            auto result = raw(id);
            uses.emplace(start, std::make_pair(result, used));
            return result;
        };
        std::vector<word> outputs;
        const bool zero = std::all_of(roots.begin(), roots.end(), [&](Id t) { return t == a.integer(0); });
        if (zero)
            outputs.assign(g.basis, b.add({}));
        else
            for (Id id : roots) {
                used = 0;
                outputs.push_back(emit(id));
                if (used != all && id != a.integer(0))
                    throw std::invalid_argument("Missing massive spin factors");
            }
        row.tape = b.finish(outputs);
        p.project.helicities.push_back(target);
        if (zero)
            p.project.exact_zero_helicities.push_back(target);
        p.project.spin_plans.push_back({"graph", row.tape.workspace_size()});
        g.rows.push_back(std::move(row));
    }
    void finish() {
        if (p.colored && g.metric.empty()) {
            // An identically vanishing colored family has no nonzero basis.
            if (p.project.exact_zero_helicities.size() != g.rows.size())
                throw unsupported("Missing color decomposition");
            g.metric.push_back({1});
            g.steps.resize(48);
        }
        for (auto z : p.defaults)
            g.defaults.push_back({z.real(), z.imag()});
        p.project.has_fixed_helicity_spin_sum = true;
        p.project.numerical_method = NumericalMethod::Graph;
        g.validate();
    }
};
