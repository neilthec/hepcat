// Table 1 checks both pole forms of each signed amplitude against an independent
// Feynman calculation. Four lanes hold four phase-space points. Each lane has
// its own momenta, external spinors, gauge normalization and compensated sum.
//
// Compile this file once to prepare the straight-line numerator of each
// fraction. Compile it again with HEPCAT_SIGNED_KERNEL naming the generated
// header to run the checks. See constructive-reconstruction.md for both calls.
#include "contracted-evaluation.hpp"
#include <cstdint>
#include <stdexcept>

namespace cq = contracted_qed;

static std::uint64_t table_signature(const char* path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("Could not open the contracted table");
    std::uint64_t value = 14695981039346656037ULL;
    for (char c; file.get(c);)
        value = (value ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
    return value;
}

#ifndef HEPCAT_SIGNED_KERNEL

// The independent scalar evaluator interprets these same local_polynomial
// nodes. Compile the operations once, keeping their original order. At the
// mass used in Table 1 the polynomial variable m is identically one.
struct expression {
    std::string name;
    int constant = 0;
    bool literal() const { return name.empty(); }
    std::string code() const {
        if (!literal()) return name;
        return "Z{lane{}+" + std::to_string(constant) + ".0,lane{}}";
    }
};

static void emit_fraction(std::size_t index, const cq::local_polynomial& poly) {
    std::map<std::string, expression> assigned;
    std::vector<expression> nodes;
    std::cout << "static __attribute__((noinline)) Z eval" << index
              << "(const Z* words,const unsigned* image) {\n";
    auto assign = [&](const std::string& code) {
        auto found = assigned.find(code);
        if (found != assigned.end()) return found->second;
        expression variable{"v" + std::to_string(assigned.size())};
        assigned.emplace(code, variable);
        std::cout << " const Z " << variable.name << '=' << code << ";\n";
        return variable;
    };
    for (auto node : poly.nodes) {
        expression value;
        if (node.op == 0) {
            if (poly.variables.at(node.left) == "m") value.constant = 1;
            else value = assign("words[image[" + std::to_string(node.left) + "]]");
        } else if (node.op == 1) {
            value.constant = node.left;
        } else {
            auto a = nodes.at(node.left), b = nodes.at(node.right);
            const bool product = node.op == 2;
            if (a.literal() && b.literal()) {
                value.constant = product ? a.constant * b.constant : a.constant + b.constant;
            } else if (product && (a.literal() || b.literal())) {
                if (!a.literal()) std::swap(a, b);
                if (a.constant == 1) value = b;
                else if (a.constant == -1) value = assign("-" + b.name);
                else if (a.constant != 0) value = assign(std::to_string(a.constant) + ".0*" + b.name);
            } else if (!product && a.literal() && a.constant == 0) value = b;
            else if (!product && b.literal() && b.constant == 0) value = a;
            else value = assign(a.code() + (product ? "*" : "+") + b.code());
        }
        nodes.push_back(value);
    }
    std::cout << " return " << nodes.back().code() << ";\n}\n";
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Use prepare-kernel TABLE.spinors > kernel.hpp");
    cq::table table(argv[1]);
    std::cout << "constexpr std::uint64_t expected_signature=" << table_signature(argv[1]) << "ULL;\n";
    for (std::size_t i = 0; i < table.rows.size(); ++i)
        emit_fraction(i, cq::local_polynomial(table.rows[i]));
    std::cout << "static const std::array<evaluator," << table.rows.size() << "> evaluators{";
    for (std::size_t i = 0; i < table.rows.size(); ++i)
        std::cout << (i ? "," : "") << "eval" << i;
    std::cout << "};\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}

#else

#include "validation_dirac_current.hpp"
#include <charconv>
#include <limits>
#include <string_view>

constexpr std::size_t lanes = 4;
using lane = double __attribute__((vector_size(lanes * sizeof(double))));
struct Z { lane r{}, i{}; };
inline Z operator+(Z a, Z b) { return {a.r + b.r, a.i + b.i}; }
inline Z operator-(Z a, Z b) { return {a.r - b.r, a.i - b.i}; }
inline Z operator*(Z a, Z b) { return {a.r*b.r - a.i*b.i, a.r*b.i + a.i*b.r}; }
inline Z operator*(double k, Z b) { return {k*b.r, k*b.i}; }
inline Z operator-(Z a) { return {-a.r, -a.i}; }
using evaluator = Z (*)(const Z*, const unsigned*);
#include HEPCAT_SIGNED_KERNEL

static std::uint64_t unsigned_argument(std::string_view text) {
    std::uint64_t value = 0;
    auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        throw std::invalid_argument("Expected an unsigned integer");
    return value;
}

// Use the same pole products, permutations and signed compensated sum as
// contracted_qed::program. No independent amplitude enters this evaluation.
struct batch_evaluation {
    const cq::program& amp;
    std::vector<Z> words;
    std::vector<lane> poles;
    cq::real factor;

    explicit batch_evaluation(const cq::program& a)
        : amp(a), words(a.words.size() + 1),
          factor(std::pow(1.L/3, int(a.q)) * std::pow(std::sqrt(2.L), int(a.nphot))) {
        words[0].r += 1;  // m = 1
    }

    std::array<cq::complex, lanes> evaluate(const std::array<cq::point, lanes>& points,
                                            const std::vector<int>& roles, bool physical) {
        std::array<cq::complex, lanes> norm;
        for (std::size_t b = 0; b < lanes; ++b) {
            cq::kinematics kin(points[b], roles, physical, -1);
            norm[b] = kin.normalization;
            for (std::size_t j = 0; j < amp.words.size(); ++j) {
                const auto z = kin.evaluate(amp.words[j]);
                words[j+1].r[b] = z.real();
                words[j+1].i[b] = z.imag();
            }
            if (physical) {
                poles.resize(2 * kin.inv.size());
                for (std::size_t mask = 1; mask < kin.inv.size(); ++mask) {
                    poles[2*mask][b] = kin.inv[mask];
                    poles[2*mask+1][b] = kin.inv[mask] - 1;
                }
            }
        }
        Z sum{}, lost{};
        for (std::size_t h = 0; h < amp.pieces.size(); ++h) {
            const auto numerator = evaluators[h];
            for (const auto& image : amp.pieces[h].images) {
                const Z value = numerator(words.data(), image.vars.data());
                lane denominator = lane{} + double(image.sign);
                for (auto i : image.poles) denominator *= poles[i];
                const Z term{value.r / denominator, value.i / denominator};
                const Z y = term - lost, next = sum + y;
                lost = (next - sum) - y;
                sum = next;
            }
        }
        std::array<cq::complex, lanes> result;
        for (std::size_t b = 0; b < lanes; ++b)
            result[b] = factor * cq::complex(sum.r[b], sum.i[b]) / norm[b];
        return result;
    }
};

int main(int argc, char** argv) try {
    if (argc != 4 && argc != 5)
        throw std::invalid_argument("Use check TABLE.spinors POINTS FIRST_SEED [--check-scalar]");
    const bool check_scalar = argc == 5;
    if (check_scalar && std::string(argv[4]) != "--check-scalar")
        throw std::invalid_argument("Unknown option");
    const auto count = unsigned_argument(argv[2]), first = unsigned_argument(argv[3]);
    if (!count || count-1 > std::numeric_limits<std::uint64_t>::max()-first)
        throw std::invalid_argument("Invalid point count or seed range");
    if (expected_signature != table_signature(argv[1])) throw std::runtime_error("Wrong table for this kernel");
    const cq::table table(argv[1]);
    const cq::program amp(table);
    if (evaluators.size() != amp.pieces.size()) throw std::runtime_error("Missing numerator");
    batch_evaluation evaluate(amp);
    std::vector<cq::real> masses;
    std::vector<int> roles;
    for (const auto& leg : table.legs) {
        roles.push_back(leg == "e" ? 1 : leg == "E" ? -1 : 2);
        masses.push_back(leg == "A.+" ? 0 : 1);
    }
    constexpr cq::real e = 1.L/3, m = 1;
    bool any_flags = false;
    std::cout << "photons negatives points max_physical max_spurious worst_physical_seed worst_spurious_seed physical_s spurious_s feynman_s failures\n";
    using seconds = std::chrono::duration<double>;
    for (unsigned neg = 0; neg <= table.nphot; ++neg) {
        for (unsigned i = 0; i < table.nphot; ++i)
            roles[roles.size()-table.nphot+i] = i+neg >= table.nphot ? -2 : 2;
        cq::dirac_current::recursion reference(roles);
        cq::real worst[2]{}, elapsed[3]{};
        std::uint64_t seeds[2]{first, first}, flags = 0;
        for (std::uint64_t offset = 0; offset < count; ) {
            const auto valid = std::min<std::uint64_t>(lanes, count-offset);
            std::array<cq::point, lanes> points;
            std::array<cq::complex, lanes> independent;
            for (std::size_t b = 0; b < lanes; ++b)
                points[b] = cq::sample_point(masses, first+offset+std::min<std::size_t>(b,valid-1));
            auto start = cq::clock_type::now();
            for (std::size_t b = 0; b < valid; ++b)
                independent[b] = reference(points[b],e,cq::dirac_current::gauge::independent);
            elapsed[2] += seconds(cq::clock_type::now()-start).count();
            for (unsigned g = 0; g < 2; ++g) {
                start = cq::clock_type::now();
                const auto values = evaluate.evaluate(points, roles, g == 0);
                elapsed[g] += seconds(cq::clock_type::now()-start).count();
                for (std::size_t b = 0; b < valid; ++b) {
                    const auto scale = std::max(std::abs(values[b]),std::abs(independent[b]));
                    const auto error = scale ? std::abs(values[b]-independent[b])/scale : 0;
                    const auto seed = first+offset+b;
                    if (!std::isfinite(error) || !std::isfinite(scale) || scale == 0 || error > 1e-7L) {
                        ++flags;
                        std::cerr << "flagged " << neg << ' ' << g << ' ' << seed << ' '
                                  << std::setprecision(16) << error << '\n';
                    }
                    if (error > worst[g]) { worst[g] = error; seeds[g] = seed; }
                    if (check_scalar) {
                        const auto scalar = amp(points[b],roles,g == 0,e,m);
                        const auto scale2 = std::max(std::abs(scalar),std::abs(values[b]));
                        if (!std::isfinite(std::abs(values[b]-scalar)) || std::abs(values[b]-scalar) > 5e-11L*scale2)
                            throw std::runtime_error("Scalar polynomial disagrees at seed " + std::to_string(seed));
                    }
                }
            }
            offset += valid;
        }
        std::cout << std::setprecision(7) << table.nphot << ' ' << neg << ' ' << count << ' '
                  << worst[0] << ' ' << worst[1] << ' ' << seeds[0] << ' ' << seeds[1] << ' '
                  << elapsed[0] << ' ' << elapsed[1] << ' ' << elapsed[2] << ' ' << flags << std::endl;
        any_flags = any_flags || flags != 0;
    }
    return any_flags ? 2 : 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
#endif
