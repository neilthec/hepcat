// Generate two ways to evaluate a synthetic pair of interfering amplitudes.
// Tiny complex inputs exercise both split and already contracted vector legs.
#include "spinas_spin_tensor.hpp"
#include <iostream>

std::string generate(unsigned budget) {
    hepcat::spinas_detail::spin_tensor_plan p(budget);
    using shape = std::vector<int>;
    std::vector<unsigned> roots;
    for (int color = 0; color < 2; ++color) {
        std::vector<unsigned> terms;
        for (int t = 0; t < 8; ++t) {
            std::vector<unsigned> factors;
            for (int leg = 0; leg < 8; ++leg) {
                shape degree(8);
                degree[leg] = 1;
                const auto index = std::to_string(64 * color + 8 * t + leg);
                const auto a = "a0[" + index + "]", b = "a1[" + index + "]";
                if (t == 7) {
                    degree[leg] = 2;
                    factors.push_back(p.leaf(degree, {a + "*" + a, "2.*" + a + "*" + b, b + "*" + b}));
                } else
                    factors.push_back(p.leaf(degree, {a, b}));
            }
            auto line = p.combine(factors, false);
            terms.push_back(t == 7 ? line : p.combine({line, line}, false));
        }
        roots.push_back(p.combine(terms, true));
    }
    return p.emit(roots, shape(8, 2), "std::norm(basis0 - 2. * basis1)");
}

// Two helicity rows share both the vector spin slots and a color coefficient.
// Their color amplitudes must interfere within each row, never across rows.
std::string shared_rows() {
    hepcat::spinas_detail::spin_tensor_plan p(256, true);
    const auto x = p.leaf({1}, {"a0[0]", "a1[0]"});
    const auto y = p.leaf({1}, {"a0[1]", "a1[1]"});
    const auto common = p.combine({x,y}, true);
    auto first = p.combine({common,x}, false);
    const auto second = p.combine({common,y}, false);
    const auto copy = p.leaf({1}, {"a0[0]", "a1[0]"});
    if (copy != x || p.combine({copy,y}, true) != common ||
        p.combine({copy,common}, false) != first)
        throw std::runtime_error("Missed shared spinor subexpression");
    p.row(2, 2);
    p.row(2, 1);
    return p.emit({first,second,second,first}, {2}, "std::norm(basis0 - 2. * basis1)");
}

int main() {
    const auto full = generate(262144), tiled = generate(26000);
    if (full.empty() || full.find("block<") != std::string::npos ||
        tiled.find("block<") == std::string::npos || !generate(1000).empty())
        throw std::runtime_error("Unexpected tensor workspace selection");
    std::cout << R"cpp(
#include <algorithm>
#include <array>
#include <complex>
#include <vector>
using cdouble = std::complex<double>;
using ldouble = double;
template<class T, bool> T* spin_workspace(unsigned n) {
    static std::vector<T> data;
    data.resize(n);
    return data.data();
}
cdouble a0[128], a1[128];
double full() {
)cpp" << full << "}\ndouble tiled() {\n" << tiled
        << "}\ndouble shared() {\n" << shared_rows() << R"cpp(
}
int main() {
    for (int i = 0; i < 128; ++i) {
        a0[i] = cdouble(i%7-3,i%11-5) / 5.;
        a1[i] = cdouble(i%13-6,i%19-9) / 7.;
    }
    // Independent baseline. Sum the two column assignments of longitudinal
    // vectors at amplitude level, then normalize and square each projection.
    std::vector<cdouble> projections(6561);
    std::vector<unsigned> multiplicity(6561);
    for (unsigned slots = 0; slots < 65536; ++slots) {
        unsigned index = 0;
        for (int leg = 7; leg >= 0; --leg)
            index = 3*index + ((slots>>leg)&1) + ((slots>>(8+leg))&1);
        ++multiplicity[index];
        for (int t = 0; t < 16; ++t) {
            cdouble value(t < 8 ? 1. : -2.);
            for (int slot = 0; slot < 16; ++slot)
                value *= ((slots>>slot)&1 ? a1 : a0)[8*t + slot%8];
            projections[index] += value;
        }
    }
    double expected = 0;
    for (unsigned i = 0; i < 6561; ++i)
        expected += std::norm(projections[i]) / multiplicity[i];
    for (auto value : {full(), tiled()})
        if (!(std::abs(value-expected) <= 1.e-11 * expected)) return 1;
    cdouble first[3]{}, second[3]{};
    for (int i = 0; i < 2; ++i) {
        const auto common = i ? a1[0]+a1[1] : a0[0]+a0[1];
        for (int j = 0; j < 2; ++j) {
            first[i+j] += common * (j ? a1[0] : a0[0]);
            second[i+j] += common * (j ? a1[1] : a0[1]);
        }
    }
    double sum = 0;
    for (int i = 0; i < 3; ++i)
        sum += (2.*std::norm(first[i]-2.*second[i]) +
                std::norm(second[i]-2.*first[i])) / (i == 1 ? 2. : 1.);
    if (!(std::abs(shared()-sum) <= 1.e-12 * sum)) return 2;
}
)cpp";
}
