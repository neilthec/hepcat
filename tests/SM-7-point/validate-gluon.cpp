// Independent numerical evaluation of the CalcHEP gluon rules. Validation only.
// Compile with c++ -O2 -std=c++17 -Icsource tests/SM-7-point/validate-gluon.cpp
// followed by build/libhepcat_reduce.a -lgmpxx -lgmp -pthread -o build/validate-gluon
// build/validate-gluon . --cross-check 128 961877
// build/validate-gluon . DATA/expressions 100000 961877 > signed.tsv
// Append a state number to run just that helicity, including in a split job.
// Compare with all ordinary four- and five-gluon diagrams before using the
// numerical contraction on frozen seven-point graphs. No expressions are saved.
#include "../SM-6-point/expression-archive.hpp"
#include "chart_scalar.hpp"
#include "generation_feynman.hpp"
#include "model_expression.hpp"
#include "validation.hpp"
#include "validation_color.hpp"
#include "validation_feynman.hpp"
#include "validation_precision_parameters.hpp"
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace {
using namespace hepcat;
using namespace hepcat::validation;
using validation_detail::color_basis;
using chart_detail::mix;
using wide = precision::number;
using names = std::vector<std::string>;
namespace fs = std::filesystem;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

struct parameters_for_check {
    parameters values;
    wide_parameters exact;
    explicit parameters_for_check(const model& m)
        : values(model_parameters(m)), exact(precise_model_parameters(m)) {}
};

struct couplings {
    wide three, auxiliary;
    couplings(const model& m, const parameters_for_check& p) {
        const auto& g = m.particle("G");
        const auto& t = m.particle("G.t");
        require(m.is_feynman() && g.pdg == 21 && g.spin2 == 2 && g.color == 8 &&
                g.name == g.antiname && g.mass == "0" && t.auxiliary == "T" && t.color == 8,
                "Expected the massless adjoint gauge field and its contact auxiliary");
        Algebra a(&m.algebra());
        auto tensor = [&](const std::string& text) {
            return model_detail::parse_expression(a, text, a.atom("\"Feynman\""), {false,false,false}, true);
        };
        bool cubic = false, contact = false;
        for (const auto& v : m.vertices()) {
            // A tree containing foreign fields would have to end on a
            // vertex with just one such field. Reject unsupported rules.
            if (std::count_if(v.legs.begin(), v.legs.end(), [](const auto& s) {
                    return s != "G" && s != "G.t";
                }) >= 2) continue;
            if (!cubic && v.legs == names{"G","G","G"} &&
                v.expression == tensor("m2.p3*m1.m3-m1.p3*m2.m3+m3.p1*m1.m2-m2.p1*m1.m3-m3.p2*m1.m2+m1.p2*m2.m3")) {
                three = precise_scalar(a, v.factor, p.exact);
                cubic = true;
            } else if (!contact && v.legs == names{"G","G","G.t"} &&
                       v.expression == tensor("m1.m3*m2.M3-m1.M3*m2.m3")) {
                auxiliary = precise_scalar(a, v.factor, p.exact);
                contact = true;
            } else {
                throw std::runtime_error("Unsupported vertex in the gluon reference sector");
            }
        }
        require(cubic && contact, "Incomplete gluon reference rules");
    }
};

// A cut with fixed external colors can carry very few nonzero adjoint
// components. If no product of structure constants contributes, the
// independent result is exactly zero. Never discard a sampled point.
struct join {
    unsigned left, right, out; // initially (8 * mask + color), then compact offsets
    int structure;
};
struct draw {
    point p;
    std::array<unsigned,7> colors{};
    std::vector<join> steps;
    // For each surviving current store (8 * mask + color).
    std::vector<unsigned> labels;
    explicit draw(unsigned n, std::uint64_t seed) : p(sample_point(std::vector<real>(n,0),seed)) {
        const unsigned end = (1u << (n-1)) - 1;
        const auto& basis = color_basis::instance();
        std::array<unsigned,64> active{};
        // There are at most 301
        // unordered partitions across all nonempty subsets of six leaves,
        // with up to 8^3 color assignments. Only realized ones are stored.
        std::vector<join> candidates;
        for (unsigned i = 0; i < n; ++i) {
            colors[i] = mix(p.color_seed ^ mix(i+1)) % 8;
            if (i+1 < n) active[1u<<i] = 1u << colors[i];
        }
        for (unsigned mask = 1; mask <= end; ++mask) {
            for (unsigned x = (mask-1)&mask; x; x = (x-1)&mask) {
                const unsigned y = mask^x;
                if (x > y) continue;
                for (unsigned i = 0; i < 8; ++i) if (active[x] & (1u << i))
                    for (unsigned j = 0; j < 8; ++j) if (active[y] & (1u << j))
                        for (unsigned k = 0; k < 8; ++k) {
                            if (mask == end && k != colors[n-1]) continue;
                            const int f = basis.structure[i][j][k];
                            if (!f) continue;
                            active[mask] |= 1u << k;
                            candidates.push_back({8*x+i,8*y+j,8*mask+k,f});
                        }
            }
        }
        if (!active[end]) return;
        // A nonzero subtree can still be disconnected from the root by
        // an exact color zero. Drop it before allocating replay registers.
        std::array<bool,512> used{};
        used[8*end + colors[n-1]] = true;
        for (auto it = candidates.rbegin(); it != candidates.rend(); ++it) {
            if (!used[it->out]) continue;
            used[it->left] = used[it->right] = true;
        }
        std::array<unsigned,512> offset{};
        for (unsigned i = 0; i < n; ++i) {
            const auto label = i+1 == n ? colors[i] : 8*(1u << i)+colors[i];
            offset[label] = i;
            labels.push_back(label);
        }
        for (unsigned i = 0; i < 8*(end+1); ++i)
            if (used[i] && __builtin_popcount(i/8) > 1) {
                offset[i] = labels.size();
                labels.push_back(i);
            }
        for (const auto& c : candidates) if (used[c.out])
            steps.push_back({offset[c.left],offset[c.right],offset[c.out],c.structure});
    }
};

// Use identical formulas on the ordinary chart and on its 160-bit replay.
complex inverse(complex x) { return 1.L/x; }
wide inverse(const wide& x) { return x.reciprocal(); }
real magnitude(complex x) { return std::abs(x); }
real magnitude(const wide& x) { return precision::narrow_real(x.magnitude()); }
template<class C> C convert(const wide& x) {
    if constexpr (std::is_same_v<C, complex>) return x.narrow();
    else return x;
}
template<class C> C integer(int x) { return C(complex(real(x),0)); }
template<class C> using vector = std::array<C,4>;
template<class C> C dot(const vector<C>& a, const vector<C>& b) {
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
}

// The same two massless polarization conventions as validation_feynman.cpp.
template<class C, class Chart>
vector<C> polarization(const Chart& p, unsigned k, bool plus) {
    const auto xi = p.reference(k+1, plus);
    const auto& a = plus ? xi : p.angles[k];
    const auto& b = plus ? p.squares[k] : xi;
    const auto& h = plus ? p.angles[k] : p.squares[k];
    const auto den = xi[1]*h[0]-xi[0]*h[1];
    static const C sqrt_two = convert<C>(integer<wide>(2).square_root());
    const auto factor = inverse(sqrt_two * (plus ? -den : den));
    const C i(complex(0,1));
    return {factor*(a[0]*b[0]+a[1]*b[1]), factor*(a[0]*b[1]+a[1]*b[0]),
            factor*i*(a[0]*b[1]-a[1]*b[0]), factor*(a[0]*b[0]-a[1]*b[1])};
}

template<class C> struct current {
    vector<C> gluon{};
    std::array<C,6> tensor{}; // antisymmetric, components with i < j
};
template<class C> struct result {
    C value{};
    real scale = 0;
};

// Evaluate the rule tensors, with the last gluon as the external root.
// Each unordered disjoint split contributes G G -> G, G G -> G.t
// and both placements of G G.t -> G. No propagator denominator on G.t.
// Color normalization follows validation_color.hpp. As in generation_feynman,
// vertex and line phases cancel except for -i at each ordered adjoint triple.
template<class C, class Chart>
result<C> reference(const draw& sample, const Chart& p, unsigned state, const couplings& rules) {
    if (sample.steps.empty()) return {};
    const unsigned n = p.momenta.size(), end = (1u << (n-1)) - 1;
    const C minus_i(complex(0,-1));
    const C g = minus_i*convert<C>(rules.three), t = minus_i*convert<C>(rules.auxiliary);
    static const auto metrics = [] {
        std::array<std::array<C,8>,2> m;
        for (int i = 0; i < 8; ++i) {
            const auto x = integer<wide>(color_basis::metric(i));
            m[0][i] = convert<C>(x.reciprocal());
            m[1][i] = convert<C>(x.square_root().reciprocal());
        }
        return m;
    }();
    const auto& metric = metrics[0];
    const auto& external = metrics[1];
    std::vector<current<C>> values(sample.labels.size());
    std::vector<vector<C>> momenta(end+1);
    std::vector<C> propagator(end+1);
    for (unsigned i = 0; i < n; ++i) {
        const unsigned mask = i+1 == n ? 0u : 1u << i;
        auto& field = values[i].gluon;
        field = polarization<C>(p, i, !(state & (1u << i)));
        for (unsigned j = 0; j < 4; ++j) {
            field[j] *= external[sample.colors[i]];
            momenta[mask][j] = C(p.momenta[i][j]);
        }
    }
    for (unsigned mask = 1; mask < end; ++mask) {
        const unsigned rem = mask&(mask-1);
        if (!rem) continue;
        for (unsigned j = 0; j < 4; ++j)
            momenta[mask][j] = momenta[rem][j]+momenta[mask^rem][j];
        propagator[mask] = inverse(dot(momenta[mask], momenta[mask]));
    }
    const auto& root = values[n-1].gluon;
    result<C> result;
    for (const auto& step : sample.steps) {
        const auto& left = values[step.left];
        const auto& right = values[step.right];
        auto& dest = values[step.out];
        const auto& a = left.gluon;
        const auto& b = right.gluon;
        const auto& x = momenta[sample.labels[step.left]/8];
        const auto& y = momenta[sample.labels[step.right]/8];
        const auto mask = sample.labels[step.out]/8;
        C weight = integer<C>(step.structure);
        if (mask != end) weight *= metric[sample.labels[step.out]%8];
        const C gg = g*weight, gt = t*weight, twice = gt+gt;
        const C xa = dot(x,a), xb = dot(x,b), ya = dot(y,a), yb = dot(y,b), ab = dot(a,b);
        vector<C> v{};
        for (unsigned k = 0; k < 4; ++k)
            v[k] = gg*((xa+ya+ya)*b[k] - (xb+xb+yb)*a[k] + ab*(x[k]-y[k]));
        unsigned c = 0;
        for (unsigned i = 0; i < 4; ++i) for (unsigned j = i+1; j < 4; ++j, ++c) {
            if (mask != end) dest.tensor[c] += gt*(a[i]*b[j]-b[i]*a[j]);
            // Both orientations of the antisymmetric pair enter the
            // receiving vertex, T_ij - T_ji = 2 T_ij.
            const C di = twice*(a[j]*right.tensor[c]-b[j]*left.tensor[c]);
            const C dj = twice*(a[i]*right.tensor[c]-b[i]*left.tensor[c]);
            v[i] = v[i]-di;
            v[j] = i == 0 ? v[j]-dj : v[j]+dj;
        }
        if (mask == end) {
            auto value = dot(v,root);
            result.value += value;
            result.scale += magnitude(value);
        } else {
            for (unsigned i = 0; i < 4; ++i) dest.gluon[i] += v[i]*propagator[mask];
        }
    }
    return result;
}

// Ordinary HEPCAT symbolic contraction is practical at lower multiplicity.
// Use it to test signs, color, coupling normalization and both polarizations.
Id ordinary(Algebra& a, const model& m, const names& legs) {
    require(legs.size() == 4 || legs.size() == 5, "Unexpected cross-check multiplicity");
    std::vector<Id> terms;
    for (const auto& tree : generation::diagram_plans(m,legs))
        terms.push_back(feynman_to_spinors(a,generation::sew_feynman(a,m,legs,tree)));
    require(!terms.empty(), "No Feynman trees");
    return a.add(std::move(terms));
}

Id frozen(Algebra& a, const fs::path& directory, unsigned state, const names& legs) {
    std::ifstream stream(directory / (std::to_string(state)+".expr"));
    const auto graph = sm_catalog::read_expression(stream,a);
    require(graph.particles == legs && graph.masses == names(legs.size(),"0"),
            "Wrong frozen graph order, helicity or masses");
    return graph.root;
}

template<class C>
bool compare(C left, C right, real& absolute, real& relative, real allowance = 0) {
    const real error = magnitude(left-right);
    const real scale = std::max(magnitude(left),magnitude(right));
    require(std::isfinite(error) && std::isfinite(scale) && std::isfinite(allowance),
            "Nonfinite signed comparison");
    absolute = std::max(absolute,error);
    if (scale) relative = std::max(relative,error/scale);
    return error <= validation_options{}.relative_tolerance*scale || error <= allowance;
}

numerical_check check(const expression_evaluator& candidate, const couplings& rules,
                      const std::vector<draw>& points, unsigned state, bool literal_zero,
                      bool zero_cross_check) {
    numerical_check row{};
    row.kind = "Feynman";
    for (const auto& item : points) {
        const auto& p = item.p;
        const auto lhs = candidate(p);
        const auto rhs = reference<complex>(item,p,state,rules);
        if (magnitude(lhs) || magnitude(rhs.value)) ++row.nonzero;
        if (!compare(lhs,rhs.value,row.max_absolute_error,row.max_relative_error)) {
            ++row.replays;
            if (!row.first_raw_outlier_seed) row.first_raw_outlier_seed = p.phase_seed;
            const auto chart = precision::reconstruct(p);
            const auto x = candidate.precise(p,chart);
            const auto y = reference<wide>(item,chart,state,rules);
            // Only exact graph zeros get the validation.cpp roundoff bound.
            // Sum magnitudes after partial contractions for a tighter scale.
            const real allowance = std::ldexp(y.scale,24-static_cast<int>(precision::bits));
            const bool pass = compare(x,y.value,row.max_replay_absolute_error,row.max_replay_relative_error,
                                      literal_zero ? allowance : 0);
            // For the lower-point cross-check both sides are diagram sums.
            // In a known vanishing sector check both independently against 0.
            if (!pass && !(zero_cross_check && magnitude(x) <= allowance && magnitude(y.value) <= allowance)) {
                ++row.failures;
                if (!row.first_failure_seed) row.first_failure_seed = p.phase_seed;
            }
        }
        ++row.compared;
    }
    return row;
}

void header() {
    std::cout << "state\thelicity\tstatus\trequested\tcompared\tnonzero\tfailures\tseed\tmax_absolute\tmax_relative"
                 "\treplays\treplay_max_absolute\treplay_max_relative\toutlier_seed\tfailure_seed\tdetail\n";
    std::cout.precision(std::numeric_limits<real>::max_digits10);
}

std::string optional_seed(const std::optional<std::uint64_t>& seed) {
    return seed ? std::to_string(*seed) : "";
}

bool run(const model& rules_model, const couplings& rules, const parameters_for_check& values,
         const fs::path& directory, unsigned n, std::size_t count, std::uint64_t seed,
         std::optional<unsigned> only) {
    const bool cross_check = directory.empty();
    const unsigned states = 1u << n;
    require(!only || *only < states, "Invalid state number");
    std::vector<draw> points;
    points.reserve(count);
    for (std::size_t i = 0; i < count; ++i) points.emplace_back(n,mix(seed+i));
    const auto supported = std::count_if(points.begin(),points.end(),[](const draw& d){return !d.steps.empty();});
    std::cerr << n << " gluons, " << supported << "/" << count << " nontrivial color draws\n";
    require(supported > 0, "No supported color assignment. Increase the number of samples.");
    bool success = true;
    for (unsigned state = 0; state < states; ++state) {
        if (only && state != *only) continue;
        names legs;
        std::string h;
        for (unsigned i = 0; i < n; ++i) {
            h += state & (1u << i) ? '-' : '+';
            legs.push_back("G." + h.substr(i,1));
        }
        std::cerr << "Checking " << state << " " << h << std::endl;
        Algebra a(cross_check ? &rules_model.algebra() : nullptr);
        a.setKinematics(std::vector<Id>(n,a.integer(0)),{});
        const auto root = cross_check ? ordinary(a,rules_model,legs) : frozen(a,directory,state,legs);
        const bool zero = root == a.integer(0);
        const unsigned minus = __builtin_popcount(state);
        const bool vanishing = std::min(minus,n-minus) < 2;
        const expression_evaluator evaluator(a,root,values.values,std::vector<int>(n,8),&values.exact);
        const auto row = check(evaluator,rules,points,state,zero,cross_check && vanishing);
        const bool pass = !row.failures && row.compared == count && (vanishing || row.nonzero);
        success &= pass;
        std::cout << state << '\t' << h << '\t' << (pass ? "PASS" : "FAIL") << '\t'
                  << count << '\t' << row.compared << '\t' << row.nonzero << '\t' << row.failures
                  << '\t' << seed << '\t' << row.max_absolute_error << '\t' << row.max_relative_error
                  << '\t' << row.replays << '\t' << row.max_replay_absolute_error << '\t'
                  << row.max_replay_relative_error << '\t' << optional_seed(row.first_raw_outlier_seed)
                  << '\t' << optional_seed(row.first_failure_seed) << '\t'
                  << (cross_check ? "Ordinary Feynman trees" : "Frozen graph")
                  << " vs numerical CalcHEP rule contractions" << std::endl;
    }
    return success;
}

std::uint64_t number(std::string_view text) {
    std::uint64_t value;
    const auto end = text.data()+text.size();
    auto parsed = std::from_chars(text.data(),end,value);
    require(parsed.ec == std::errc{} && parsed.ptr == end,"Expected an unsigned integer");
    return value;
}
} // namespace

int main(int argc, char** argv) try {
    require(argc == 5 || argc == 6, "Expected ROOT --cross-check|EXPRESSIONS_DIR POINTS SEED [STATE]");
    const fs::path root(argv[1]);
    const auto points = number(argv[3]), seed = number(argv[4]);
    require(points > 0, "Expected at least one draw");
    const model rules(root / "tests/reference-models/calchep",1,"Feynman");
    const parameters_for_check fp(rules);
    const couplings gluon(rules,fp);
    header();
    if (std::string_view(argv[2]) == "--cross-check") {
        require(argc == 5, "Check all four- and five-point states together");
        bool ok = run(rules,gluon,fp,{},4,points,seed,{});
        return run(rules,gluon,fp,{},5,points,seed,{}) && ok ? 0 : 1;
    }
    const model sm(root / "models",1,"SM");
    const parameters_for_check values(sm);
    std::optional<unsigned> state;
    if (argc == 6) {
        const auto selected = number(argv[5]);
        require(selected < 128, "Expected a state from 0 through 127");
        state = static_cast<unsigned>(selected);
    }
    require(*argv[2],"Missing graph directory");
    return run(rules,gluon,values,argv[2],7,points,seed,state) ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
