#include "numerical_kinematics.hpp"
#include "numerical_archive.hpp"
#include <algorithm>
#include <iostream>

namespace {
using plan = hepcat::graph_detail::kinematic_plan;
using spinas::sproduct;

void require(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

void check(cdouble result, cdouble expected, ldouble scale = 1) {
    const auto eps = std::numeric_limits<ldouble>::epsilon();
    require(std::abs(result - expected) <= 128 * eps * std::max(scale, std::abs(expected)),
            "kinematic graph disagrees with SPINAS");
}

// Test each spin combination and both chiralities against ordinary SPINAS
// products. Expand the off-shell insertion only in this independent reference.
void test_chains(bool angle, bool lm, bool rm, bool upper_left, bool upper_right) {
    plan p;
    const auto transfer = p.momentum({1, -4});
    const auto other = p.momentum({2});
    const auto third = p.momentum({3});
    const auto first = p.momentum({1});
    const auto tr = p.trace({transfer, other, third, first});
    const auto empty = p.trace({});
    const auto pair = p.trace({transfer, other});
    const plan::endpoint l{lm ? 0u : 2u, angle, upper_left, lm};
    const plan::endpoint r{rm ? 1u : 3u, angle, upper_right, rm};
    const plan::endpoint opposite{r.leg, !angle, r.upper, rm};
    const auto direct = p.chain(l, {}, r);
    const auto single = p.chain(l, {transfer}, opposite, true);
    const auto twice = p.chain(l, {transfer, other}, r);
    require(p.chain(l, {transfer, other}, r) == twice && p.momentum({1, -4}) == transfer,
            "repeated chain or momentum was not shared");
    require(p.prefix_count() == 2u * (1u + lm) && p.chain_count() == 3, "shared prefix count");
    p.finish();
    p = hepcat::graph_detail::unpack<plan>(hepcat::graph_detail::pack(p));

    plan::workspace w;
    const ldouble masses[] = {4, 12, 0, 0};
    plan::momentum_type k[] = {{5, 2, -2, 1}, {13, -3, 4, 0}, {13, 0, 5, 12}, {5, 0, 0, -5}};
    for (int pass = 0; pass < 2; ++pass) {
        p.evaluate(w, k, masses, 4);
        spinas::particle q[4];
        for (int i = 0; i < 4; ++i) {
            q[i].set_mass(masses[i]);
            q[i].set_momentum(k[i].data());
        }
        auto *a = q + l.leg, *b = q + r.leg;
        sproduct bare(angle, a, l.upper, b, r.upper);
        sproduct x(angle, a, l.upper, &q[0], b, r.upper);
        sproduct y(angle, a, l.upper, &q[3], b, r.upper);
        sproduct xc(angle, a, l.upper, &q[0], &q[1], b, r.upper);
        sproduct yc(angle, a, l.upper, &q[3], &q[1], b, r.upper);
        for (int i = 0; i <= lm; ++i) {
            for (int j = 0; j <= rm; ++j) {
                const auto value = [&](sproduct& sp) {
                    if (lm && rm)
                        return sp.v(2 * i - 1, 2 * j - 1);
                    if (lm || rm)
                        return sp.v(2 * (i + j) - 1);
                    return sp.v();
                };
                const int slot = 2 * i + j;
                check(w.chains[direct][slot], value(bare));
                check(w.chains[single][slot], value(y) - value(x), std::abs(value(y)) + std::abs(value(x)));
                check(w.chains[twice][slot], value(xc) - value(yc),
                      std::abs(value(xc)) + std::abs(value(yc)));
            }
        }
        auto t = q[0].lmat() - q[3].lmat();
        t *= q[1].umat();
        t *= q[2].lmat();
        t *= q[0].umat();
        check(w.traces[tr], t.get(0, 0) + t.get(1, 1));
        check(w.traces[empty], 2);
        check(w.traces[pair], 2 * w.dot(transfer, other));
        check(w.mass2(transfer), 16 - 2 * q[0].dot(q[3]));
        for (auto& v : k)
            std::swap(v[1], v[3]);
    }
}
} // namespace

int main() {
    for (bool angle : {false, true})
        for (bool left : {false, true})
            for (bool right : {false, true})
                for (int i = 0; i <= left; ++i)
                    for (int j = 0; j <= right; ++j)
                        test_chains(angle, left, right, !i, !j);
    std::cout << "Kinematic graph spinor, momentum and trace checks passed.\n";
}
