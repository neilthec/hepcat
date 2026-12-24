// End-to-end native graph checks with freshly sewn QED and SM interactions.
#include "numerical.hpp"
#include "numerical_archive.hpp"
#include "sewing_model.hpp"

#include <iostream>

namespace {
using namespace hepcat;
using point = numerical_process::point;
using spins = numerical_process::spins;
using family = std::vector<spinas_component>;
using legs = std::vector<std::string>;

void require(bool ok, const char* reason) {
    if (!ok)
        throw std::runtime_error(reason);
}
void near(cdouble got, cdouble expected, const char* reason) {
    if (!(std::abs(got - expected) <= 1e-9L * std::max(std::abs(got), std::abs(expected)))) {
        std::cerr << reason << " got " << got << ", expected " << expected << '\n';
        throw std::runtime_error(reason);
    }
}
template <class F> void rejects(F f) {
    try {
        f();
    } catch (const std::logic_error&) {
        return;
    }
    throw std::runtime_error("Invalid call accepted by graph evaluator");
}

family sew(const sewing_model& input, legs particles) {
    family result;
    std::size_t rows = 1;
    for (const auto& p : particles)
        if (p == "A" || p == "G")
            rows *= 2;
    for (std::size_t row = 0; row < rows; ++row) {
        auto names = particles;
        unsigned bit = 1;
        for (auto& p : names)
            if (p == "A" || p == "G") {
                p += row & bit ? ".-" : ".+";
                bit <<= 1;
            }
        std::size_t trees = 0;
        result.push_back({names, generation::sew_matched_trees(input.blocks, names, trees)});
        require(trees != 0, "Missing sewn trees");
    }
    return result;
}

template <std::size_t N> point example(const numerical_process& g, unsigned index) {
    require(g.masses().size() == N, "External mass count");
    std::array<ldouble, N> m;
    std::copy(g.masses().begin(), g.masses().end(), m.begin());
    const auto in = g.project().incoming;
    const auto p = hepcat_spinas::make_example_momenta(
        m, in, hepcat_spinas::example_center_of_mass_energy(m, in), index);
    return point(p.begin(), p.end());
}

std::size_t parameter(const numerical_process& g, const std::string& name) {
    const auto& labels = g.project().parameter_names;
    const auto it = std::find(labels.begin(), labels.end(), name);
    require(it != labels.end(), "Missing numerical parameter");
    return it - labels.begin();
}

// Independently enumerate each physical spin state. In the colored example
// evaluate all 8*8*3*3 color assignments before checking the color metric.
void explicit_sum(numerical_process& g, bool colored = false) {
    ldouble total = 0;
    for (const auto& fixed : g.project().helicities) {
        auto s = fixed;
        ldouble row = 0;
        auto visit = [&](auto& self, std::size_t leg) -> void {
            if (leg == s.size()) {
                ldouble square = 0;
                if (colored) {
                    for (unsigned i = 0; i < 8; ++i)
                        for (unsigned j = 0; j < 8; ++j)
                            for (unsigned a = 0; a < 3; ++a)
                                for (unsigned b = 0; b < 3; ++b)
                                    square += std::norm(g.amp(s, {i, j, a, b}));
                } else
                    square = std::norm(g.amp(s));
                near(g.amp_squared(s), square, "Color sum");
                row += square;
            } else if (!g.masses()[leg])
                self(self, leg + 1);
            else {
                const auto rank = g.project().spin2[leg];
                for (s[leg] = -rank; s[leg] <= rank; s[leg] += 2)
                    self(self, leg + 1);
            }
        };
        visit(visit, 0);
        near(g.fixed_helicity_spin_sum(fixed), row, "Fixed helicity");
        total += row;
    }
    require(total > 0, "Empty spin sum");
    near(g.spin_sum(), total, "Full spin sum");
    near(g.amp2(), g.project().normalization * total, "Normalized spin sum");
}

template <std::size_t N> void batch(numerical_process& g, unsigned n) {
    std::vector<point> points;
    std::vector<ldouble> expected;
    for (unsigned i = 0; i < n; ++i) {
        points.push_back(example<N>(g, i));
        g.set_momenta(points.back());
        expected.push_back(g.amp2());
    }
    const auto got = g.amp2_batch(points);
    require(got.size() == n, "Batch size");
    for (unsigned i = 0; i < n; ++i)
        near(got[i], expected[i], "Batch spin sum");
    rejects([&] { g.amp2(); });
}

void photons(const model& qed) {
    const auto expressions = sew(make_sewing_model(qed), {"e", "E", "A", "A"});
    numerical_process g(qed, expressions);
    require(g.project().complete_helicities && g.project().helicities.size() == 4, "Photon helicities");
    require(g.operation_count() > 0, "Empty arithmetic graph");
    rejects([&] { g.amp2(); });
    const auto ee = parameter(g, "EE"), me = parameter(g, "Me");
    auto values = g.get_parameters();
    values[ee] = ldouble(0.31333);
    values[me] = ldouble(0.0005);
    g.set_parameters(values);
    const auto p = example<4>(g, 13);
    const spins s{-1, 1, -2, 2};
    g.set_momenta(p);
    const auto signed_amp = g.amp(s);
    // Signed reference from the independent compiled SPINAS exporter for
    // the same deterministic point, parameters and physical spin labels.
    near(signed_amp, cdouble(-0.284488419475085L, 0.252317987638584L), "Photon phase");
    const auto square = g.amp2();
    require(g.project().normalization == 0.125, "Initial average and photon symmetry");
    explicit_sum(g);
    auto swapped = p;
    std::swap(swapped[2], swapped[3]);
    g.set_momenta(swapped);
    near(g.amp({-1, 1, 2, -2}), signed_amp, "Bose symmetry");
    rejects([&] { g.amp({-1, 1, 0, -2}); });
    values[ee] *= 2;
    g.set_parameters(values);
    rejects([&] { g.amp(s); });
    g.set_momenta(p);
    near(g.amp(s), ldouble(4) * signed_amp, "Coupling update");
    near(g.amp2(), 16 * square, "Squared coupling update");

    spinas_project metadata;
    // Archive the explicitly selected graph even for expressions with
    // inverse brackets. Automatic export keeps its native stability checks.
    spinas_export_options archive;
    archive.numerical_method = NumericalMethod::Graph;
    const auto data = prepare_numerical_graph(qed, expressions, archive, metadata);
    using namespace graph_detail;
    auto bytes = pack(data);
    evaluator restored(std::make_shared<const graph_data>(unpack<graph_data>(bytes)));
    bytes.back() ^= 1;
    rejects([&] { unpack<graph_data>(bytes); });
    rejects([&] { unpack<graph_data>(bytes.substr(0, bytes.size()/2)); });
    restored.set_parameters(values);
    restored.set_momenta(p);
    near(restored.amp(s), g.amp(s), "Archive amplitude");
    near(restored.amp2(), g.amp2(), "Archive sum");
    values[me] = ldouble(0.2);
    g.set_parameters(values);
    rejects([&] { g.set_momenta(p); });
    rejects([&] { g.amp2(); });
    batch<4>(g, 11);
    require(g.workspace_bytes() > 0, "Missing graph workspace");
}

void gluons(const model& sm, const sewing_model& input) {
    auto expressions = sew(input, {"G", "G", "t", "T"});
    numerical_process g(sm, expressions);
    g.set_widths_enabled(false);
    auto p = example<4>(g, 3);
    g.set_momenta(p);
    explicit_sum(g, true);
    require(g.project().normalization == 1. / 256, "Incoming gluon spin and color averages");
    const spins s{2, -2, 1, -1};
    const auto z = g.amp(s, {0, 1, 0, 0});
    require(std::abs(z) > 0, "Empty fixed-color amplitude");
    // Remove the explicit (+,-) component. Recover it by permuting the
    // remaining mixed-helicity amplitude, including both color slots.
    expressions.erase(expressions.begin() + 2);
    numerical_process representatives(sm, expressions);
    representatives.set_widths_enabled(false);
    representatives.set_momenta(p);
    near(representatives.amp(s, {0, 1, 0, 0}), z, "Permuted gluon component");
    near(representatives.amp2(), g.amp2(), "Spin sum with one mixed component");
    std::swap(p[0], p[1]);
    g.set_momenta(p);
    near(g.amp({-2, 2, 1, -1}, {1, 0, 0, 0}), z, "Gluon spin and color permutation");
    rejects([&] { g.amp(s); });
    rejects([&] { g.amp(s, {8, 0, 0, 0}); });
    batch<4>(g, 5);
}

// A gluon and a quark on each side exercise crossing and the nontrivial
// ordering of the external color slots. The two fermions keep their order.
void crossed(const model& sm, const sewing_model& input) {
    numerical_process a(sm, sew(input, {"t", "G", "T", "G"}));
    numerical_process b(sm, sew(input, {"G", "t", "G", "T"}));
    a.set_widths_enabled(false);
    b.set_widths_enabled(false);
    const auto p = example<4>(a, 6);
    a.set_momenta(p);
    b.set_momenta({p[1], p[0], p[3], p[2]});
    const auto z = a.amp({1, 2, -1, -2}, {0, 0, 0, 1});
    require(std::abs(z) > 0, "Empty crossed amplitude");
    near(b.amp({2, 1, -2, -1}, {0, 0, 1, 0}), z, "Crossed colors");
    near(a.amp2(), b.amp2(), "Crossed spin sums");
}

void vectors(const model& sm, const sewing_model& input) {
    const auto expressions = sew(input, {"W+", "W-", "Z", "W+", "W-"});
    numerical_process g(sm, expressions);
    require(g.projected_rows() == 1, "Vector spin projection disabled");
    const auto p = example<5>(g, 1);
    const spins s{0, -2, 0, 2, 0};
    g.set_widths_enabled(false);
    g.set_momenta(p);
    const auto zero_width = g.amp(s);
    explicit_sum(g);
    spinas_export_options small;
    small.max_spin_coefficients = 0;
    numerical_process scalar(sm, expressions, small);
    scalar.set_widths_enabled(false);
    scalar.set_momenta(p);
    require(scalar.projected_rows() == 0, "Spin coefficient budget ignored");
    near(g.amp2(), scalar.amp2(), "Bounded workspace spin sum");
    auto params = g.get_parameters();
    const auto width = parameter(g, "wZ");
    params[width] = ldouble(3);
    g.set_parameters(params);
    rejects([&] { g.spin_sum(); });
    g.set_momenta(p);
    near(g.amp(s), zero_width, "Disabled widths");
    g.set_widths_enabled(true);
    rejects([&] { g.amp(s); });
    g.set_momenta(p);
    const auto finite_width = g.amp(s);
    params[width] = ldouble(0);
    g.set_parameters(params);
    g.set_momenta(p);
    require(std::abs(finite_width - g.amp(s)) > 1e-10L * std::abs(finite_width), "Z width ignored");
    g.set_widths_enabled(false);
    g.set_momenta(p);
    near(g.amp(s), zero_width, "Width reset");
    batch<5>(g, 2);
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        throw std::invalid_argument("Expected the HEPCAT models directory");
    photons(hepcat::model(argv[1], 3, "QED"));
    const hepcat::model sm(argv[1], 1, "SM");
    const auto input = hepcat::make_sewing_model(sm);
    gluons(sm, input);
    crossed(sm, input);
    vectors(sm, input);
    std::cout << "SPINAS numerical process checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
