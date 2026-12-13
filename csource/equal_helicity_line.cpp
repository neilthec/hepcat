#include "equal_helicity_line.hpp"
#include "generation_plan.hpp"
#include "mixed_dirac_line.hpp"
#include "model.hpp"
#include <algorithm>
#include <map>
#include <set>

namespace hepcat {
namespace {
using mask = unsigned;
class line {
public:
  Algebra &a;
  int left, right;
  std::vector<int> photons;
  Id mass, coefficient;
  mask full;
  bool primary; // true selects square spinors
  std::map<std::pair<int, mask>, Id> weights;
  bool symmetric_kernel = false;

  Id spin(bool sq, int leg) {
    return a.call(
        "Spinor",
        {a.atom(leg == left || leg == right ? "\"Spin\"" : "\"Helicity\""),
         a.atom(sq ? "\"Square\"" : "\"Angle\""), a.integer(leg)});
  }
  Id chain(bool sq, int i, std::initializer_list<int> momenta, int j) {
    if (i == j && momenta.size() == 0)
      return a.integer(0);
    std::vector<Id> word{spin(sq, i)};
    for (int leg : momenta)
      word.push_back(a.call("Mom", {a.integer(leg)}));
    word.push_back(spin(sq != (momenta.size() % 2 != 0), j));
    return a.call("SpinorChain", std::move(word));
  }
  Id pole(int end, mask subset) {
    std::vector<int> labels{end};
    for (unsigned i = 0; i < photons.size(); ++i)
      if (subset & (1u << i))
        labels.push_back(photons[i]);
    std::sort(labels.begin(), labels.end());
    std::vector<Id> ids;
    for (int leg : labels)
      ids.push_back(a.integer(leg));
    return a.call("PropDen",
                  {a.call("Mom", {a.call("Multiparticle", ids)}), mass});
  }
  Id inv(Id x) { return a.pow(x, -1); }
  Id minus(Id x) { return a.mul({a.integer(-1), x}); }
  template <class F> std::vector<Id> each(mask set, F f) {
    std::vector<Id> values;
    for (unsigned i = 0; i < photons.size(); ++i)
      if (set & (1u << i))
        values.push_back(f(1u << i, photons[i]));
    return values;
  }
  template <class F> std::vector<Id> pairs(mask set, F f) {
    std::vector<Id> values;
    for (unsigned i = 0; i < photons.size(); ++i)
      if (set & (1u << i))
        for (unsigned j = i + 1; j < photons.size(); ++j)
          if (set & (1u << j))
            values.push_back(f((1u << i) | (1u << j), photons[i], photons[j]));
    return values;
  }
  // Within an outer unnormalized Bose sum, choose one representative
  // of a symmetric subset and carry the number of equivalent choices.
  // Products of labeled denominators must still visit every member.
  template <class F> std::vector<Id> sum_members(mask set, F term) {
    if (!symmetric_kernel || !set)
      return each(set, term);
    const unsigned i = __builtin_ctz(set);
    return {a.mul({a.integer(bit_count(set)), term(1u << i, photons[i])})};
  }
  template <class F> std::vector<Id> sum_pairs(mask set, F term) {
    const auto n = bit_count(set);
    if (!symmetric_kernel || n < 2)
      return pairs(set, term);
    const unsigned i = __builtin_ctz(set), j = __builtin_ctz(set & (set - 1));
    return {a.mul({a.integer(n * (n - 1) / 2), term((1u << i) | (1u << j), photons[i], photons[j])})};
  }
  Id endpoint(int i) { return chain(!primary, i, {left, right}, i); }
  Id pair_square(int i, int j) { return a.pow(chain(!primary, i, {}, j), 2); }
  Id emission(int i, mask earlier) {
    return a.add(each(earlier, [&](mask, int j) {
      return a.mul({chain(!primary, i, {}, j), chain(primary, j, {left}, i)});
    }));
  }
  // Sum the coefficient of the determinant over its marked photon pair
  // first. Every smaller subset then has only one scalar correction.
  Id physical_correction(mask set) {
    if (!(set & (set - 1)))
      return a.integer(0);
    auto key = std::make_pair(0, set);
    if (auto it = weights.find(key); it != weights.end())
      return it->second;
    auto pair_numerator = [&](mask ij, int i, int j) {
      return a.mul({pair_square(i, j), a.mul(each(ij, [&](mask k, int) {
                      return pole(left, k);
                    }))});
    };
    auto projected = [&](mask i, int leg) {
      if (bit_count(full ^ set) <= bit_count(set)) {
        const mask spectators = full ^ set;
        if (symmetric_kernel && bit_count(spectators) == 2)
          return a.mul({a.integer(2), emission(leg, spectators & -spectators)});
        return emission(leg, spectators);
      }
      return a.add({endpoint(leg), minus(emission(leg, set ^ i))});
    };
    auto terms = sum_pairs(set, [&](mask ij, int i, int j) {
      mask rest = set ^ ij;
      Id tail = a.mul(each(rest, [&](mask, int k) { return endpoint(k); }));
      if (rest && !(rest & (rest - 1))) {
        auto insertion = each(rest, [&](mask k, int leg) {
          return a.mul(
              {projected(k, leg), pole(right, k), inv(pole(right, ij))});
        });
        tail = a.add({tail, insertion.front()});
      }
      return a.mul({pair_numerator(ij, i, j), tail});
    });
    if (bit_count(set) >= 4) {
      auto singles = sum_members(set, [&](mask i, int leg) {
        return a.mul(
            {projected(i, leg), pole(right, i), physical_correction(set ^ i)});
      });
      auto pairs_correction = sum_pairs(set, [&](mask ij, int i, int j) {
        return minus(
            a.mul({a.pow(mass, 2), pair_square(i, j),
                   a.mul(each(ij, [&](mask k, int) { return pole(right, k); })),
                   physical_correction(set ^ ij)}));
      });
      terms.insert(terms.end(), singles.begin(), singles.end());
      terms.insert(terms.end(), pairs_correction.begin(),
                   pairs_correction.end());
    }
    return weights.emplace(key, a.mul({a.add(terms), inv(pole(right, set))}))
        .first->second;
  }
  static unsigned bit_count(mask set) {
    unsigned count = 0;
    for (; set; set &= set - 1)
      ++count;
    return count;
  }
  Id physical_current(mask set) {
    Id leading = a.mul(each(set, [&](mask, int i) { return endpoint(i); }));
    Id numerator = a.add(
        {leading, minus(a.mul({a.pow(mass, 2), physical_correction(set)}))});
    return a.mul({numerator, a.mul(each(set, [&](mask i, int) {
                    return inv(pole(right, i));
                  }))});
  }
  Id insertion(int ref, int i, int p) {
    if (p == ref || p == i) return a.integer(0);
    if (p == left || p == right) return chain(primary, ref, {p}, i);
    return a.mul({chain(primary, ref, {}, p), chain(!primary, p, {}, i)});
  }
  Id spurious_leading(int ref, mask set) {
    return a.mul(each(set, [&](mask, int i) {
      return a.mul({insertion(ref, i, left), inv(chain(primary, ref, {}, i))});
    }));
  }
  Id spurious_emission(int ref, mask set, mask bit, int i) {
    auto direct = each(set ^ bit, [&](mask, int p) { return insertion(ref, i, p); });
    auto opposite = each(full ^ set, [&](mask, int p) { return insertion(ref, i, p); });
    direct.push_back(insertion(ref, i, left));
    opposite.push_back(insertion(ref, i, right));
    opposite.erase(std::remove(opposite.begin(), opposite.end(), a.integer(0)), opposite.end());
    return opposite.size() < direct.size() ? minus(a.add(opposite)) : a.add(direct);
  }
  Id spurious_correction(int ref, mask set) {
    if (bit_count(set) < 2) return a.integer(0);
    const auto key = std::make_pair(ref, set);
    if (auto it = weights.find(key); it != weights.end()) return it->second;
    auto terms = sum_pairs(set, [&](mask pair, int i, int j) {
      const mask rest = set ^ pair;
      Id tail = spurious_leading(ref, rest);
      if (bit_count(rest) == 1) {
        tail = each(rest, [&](mask k, int leg) {
          return a.mul({inv(chain(primary, ref, {}, leg)),
              a.add({insertion(ref, leg, left),
                     a.mul({pole(left, k), spurious_emission(ref, set, k, leg), inv(pole(left, pair))})})});
        }).front();
      }
      return a.mul({pair_square(i, j), tail});
    });
    if (bit_count(set) > 3) {
      auto singles = sum_members(set, [&](mask bit, int i) {
        return a.mul({pole(left, bit), spurious_emission(ref, set, bit, i),
                      inv(chain(primary, ref, {}, i)), spurious_correction(ref, set ^ bit)});
      });
      terms.insert(terms.end(), singles.begin(), singles.end());
    }
    return weights.emplace(key, a.mul({a.add(terms), inv(pole(left, set))})).first->second;
  }
  Id spurious_current(int ref, mask set) {
    return a.mul({a.add({spurious_leading(ref, set),
                         minus(a.mul({a.pow(mass, 2), spurious_correction(ref, set)}))}),
                  a.mul(each(set, [&](mask i, int) { return inv(pole(left, i)); }))});
  }
  // In a common photon gauge the scalar emission vertices contain a
  // single sandwich. An ordered pair anchors the end of the charged line;
  // the remaining photons occur in their order under the full Bose sum.
  Id ordered_equal_spurious() {
    const auto count = photons.size();
    const int ref = photons[count - 2], partner = photons.back();
    const mask ref_bit = 1u << (count - 2);
    std::vector<Id> factors{coefficient,
                            mass,
                            chain(primary, left, {}, right),
                            chain(!primary, ref, {}, partner),
                            inv(chain(primary, ref, {}, partner)),
                            inv(pole(right, ref_bit))};
    mask prefix = 0;
    for (size_t i = 0; i < count - 2; ++i) {
      const mask bit = 1u << i;
      const mask opposite = full ^ (prefix | bit | ref_bit);
      const bool use_right = bit_count(opposite) < bit_count(prefix);
      auto labels = each(use_right ? opposite : prefix, [&](mask, int leg) { return a.integer(leg); });
      labels.insert(labels.begin(), a.integer(use_right ? right : left));
      const Id momentum =
          a.call("Mom", {labels.size() == 1 ? labels.front() : a.call("Multiparticle", labels)});
      Id vertex = a.call("SpinorChain", {spin(primary, ref), momentum, spin(!primary, photons[i])});
      factors.push_back(use_right ? minus(vertex) : vertex);
      factors.push_back(inv(chain(primary, ref, {}, photons[i])));
      prefix |= bit;
      factors.push_back(
          inv(bit_count(prefix) <= bit_count(full ^ prefix) ? pole(left, prefix) : pole(right, full ^ prefix)));
    }
    return a.mul(factors);
  }

  Id equal(bool physical) {
    auto terms = sum_pairs(full, [&](mask ij, int i, int j) {
      if (physical)
        return a.mul({pair_square(i, j), physical_current(full ^ ij)});
      return a.mul({chain(!primary, i, {}, j), inv(chain(primary, i, {}, j)),
                    a.add(sum_members(ij, [&](mask k, int leg) {
                      return a.mul({spurious_current(leg, full ^ ij),
                                    inv(pole(right, k))});
                    }))});
    });
    const Id sign_coefficient = physical && photons.size() % 2 ? minus(coefficient) : coefficient;
    return a.mul(
        {sign_coefficient, mass, chain(primary, left, {}, right), a.add(terms),
         physical ? a.mul(each(full,
                               [&](mask i, int) { return inv(pole(left, i)); }))
                  : a.integer(1)});
  }

};
} // namespace

std::optional<dirac_line_result> certified_dirac_line(
    Algebra& a, const model& vertices, const std::vector<std::string>& external, bool physical) {
  int left = 0, right = 0;
  std::vector<int> photons;
  for (std::size_t i = 0; i < external.size(); ++i) {
    const auto &p = vertices.particle(external[i]);
    if (p.color != 1)
      return {};
    if (p.spin2 == 2 && p.mass == "0")
      photons.push_back(i + 1);
    else if (p.spin2 == 1 && p.mass != "0" && p.name != p.antiname) {
      int &end = external[i] == p.name ? left : right;
      if (end)
        return {};
      end = i + 1;
    } else
      return {};
  }
  if (!left || !right ||
      vertices.antiparticle(external[left - 1]) != external[right - 1] ||
      photons.size() < (physical ? 2u : 4u) || photons.size() > 7)
    return {};
  std::size_t orders = 1;
  for (std::size_t k = 2; k <= photons.size(); ++k)
    orders *= k;
  // Different vector species need not be Bose symmetric.
  if (!std::all_of(photons.begin(), photons.end(), [&](int k) {
        return vertices.particle(external[k-1]).name == vertices.particle(external[photons.front()-1]).name; })) return {};
  // Certify every topology and every ordered cubic factor against the model.
  // Additional contact, exchange or nonminimal couplings invalidate this
  // identity.
  std::set<std::vector<int>> seen;
  auto plans = generation::spinor_tree_plans(vertices, external);
  if (plans.size() != orders)
    return {};
  const auto &m = vertices.algebra();
  std::map<int, std::pair<bool, Id>> factors;
  std::map<int, std::size_t> factor_rows;
  for (const auto &plan : plans) {
    if (plan.terms.size() != 1)
      return {};
    const auto &tree = plan.terms.front();
    if (tree.sign != 1 || tree.vertices.size() != photons.size() ||
        tree.edges.size() + 1 != photons.size())
      return {};
    int port = left;
    std::vector<int> order;
    while (port != right) {
      auto it = std::find_if(tree.vertices.begin(), tree.vertices.end(),
                             [&](const auto &v) {
                               return v.slots.size() == 3 && v.slots[0] == port;
                             });
      if (it == tree.vertices.end() || order.size() == photons.size())
        return {};
      const auto &row = vertices.vertices()[it->row];
      auto photon = it->slots[2];
      if (photon <= 0 || static_cast<std::size_t>(photon) > external.size() ||
          row.legs[0] != external[left - 1] ||
          row.legs[1] != external[right - 1] ||
          row.legs[2] != external[photon - 1] ||
          std::find(photons.begin(), photons.end(), photon) == photons.end())
        return {};
      auto [entry, fresh] = factor_rows.emplace(photon, it->row);
      if (entry->second != it->row)
        return {};
      if (fresh) {
        if (!leg_independent_scalar(m, row.factor)) return {};
        const auto shape = a.simplify(a.parse(m.format(row.expression)));
        auto matches = [&](bool square) {
          const std::string type = square ? "Square" : "Angle";
          const std::string x = square ? "xTildeFactor" : "xFactor";
          return shape == a.simplify(a.parse("Times[ConstructiveDiagrams`" + x +
              "[1,2],SpinorChain[Spinor[\"Spin\",\"" + type + "\",1],Spinor[\"Spin\",\"" + type + "\",2]]]"));
        };
        const bool sq = matches(true);
        if (!sq && !matches(false)) return {};
        factors.emplace(photon,
                        std::make_pair(sq, a.parse(m.format(row.factor))));
      }
      port = it->slots[1];
      order.push_back(photon);
    }
    if (order.size() != photons.size() || !seen.insert(order).second)
      return {};
  }
  std::vector<Id> couplings;
  for (int leg : photons) couplings.push_back(factors.at(leg).second);
  std::vector<int> positive, negative;
  for (int leg : photons)
    (factors.at(leg).first ? negative : positive).push_back(leg);
  if (!positive.empty() && !negative.empty()) {
    const Id value = mixed_dirac_line(a, left, right, a.masses()[left-1], a.mul(couplings),
                                      positive, negative, physical);
    return dirac_line_result{value, std::nullopt, {}};
  }
  if (!std::all_of(photons.begin(), photons.end(), [&](int leg) {
        return external[leg-1] == external[photons.front()-1]; })) return {};
  line current{a, left, right, photons, a.masses()[left-1], a.mul(couplings),
               (1u << photons.size()) - 1, factors.at(photons.front()).first, {}};
  // The subset recurrence is the second-order Dirac line (Morgan,
  // hep-ph/9502230). It uses the cubic factors of the supplied model.
  auto folded = current;
  folded.symmetric_kernel = true;
  const Id explicit_sum = current.equal(physical);
  // With at most one spectator the terminal pair is already explicit.
  if (photons.size() < 4) return dirac_line_result{explicit_sum, std::nullopt, {}};
  Id kernel = a.mul({a.pow(a.integer(orders), -1), folded.equal(physical)});
  if (!physical) {
    const Id ordered = current.ordered_equal_spurious();
    if (expression_complexity(a, ordered) < expression_complexity(a, kernel)) kernel = ordered;
  }
  return dirac_line_result{explicit_sum, kernel, std::move(photons)};
}
} // namespace hepcat
