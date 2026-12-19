/*
Run from the repository root, adjusting CH for the local CalcHEP installation.
set -e
CH=../CalcHEP/calchep_3.9.2
mkdir -p tests/results/qed-mc
c++ -std=c++17 -I"$CH/include" -I"$CH/c_source/num/include" \
    -I"$CH/c_source/chep_crt/include" -I"$CH/c_source/getmem/include" \
    tests/qed-mc/aliases.cpp -o tests/results/qed-mc/aliases
tests/results/qed-mc/aliases
*/
// The unused process template normally gets this typedef from SPINAS.
using ldouble = long double;
#include "../../source/internal/export/calchep-spinas-runtime.hpp"

// Mock only the live Composites table, with the ABI of the installed comp.h.
extern "C" {
int nComps = 4;
decltype(nCompParts) nCompParts = {1, 3, 3, 1};
decltype(compName) compName = {"a", "l", "j", "lcut"};
decltype(compParts) compParts = {{"A"}, {"e", "E", "m"}, {"g", "u", "U"}, {"e"}};
}

namespace {
constexpr int incoming = 2, outgoing = 8, total = incoming + outgoing;
char e[] = "e", E[] = "E", A[] = "A", mu[] = "m", g[] = "g", u[] = "u", U[] = "U";
char* names[total] = {e, E, A, A, e, E, mu, g, u, U};
char groups[] = "  aallljjj";
double p[total * 4] = {500, 0, 0, 500, 500, 0, 0, -500};

// Synthetic momenta for the cut alone. A massive lepton distinguishes rapidity
// from pseudorapidity. The chosen close pair straddles the azimuthal boundary.
void momentum(int i, double y, double phi) {
  const double pt = 12., mt = groups[i] == 'l' ? 15. : pt;
  p[4*i] = mt * std::cosh(y);
  p[4*i+1] = pt * std::cos(phi);
  p[4*i+2] = pt * std::sin(phi);
  p[4*i+3] = mt * std::sinh(y);
}

void isolate(int i, int j) {
  for (int k = incoming; k < total; ++k) momentum(k, 0.75 * (k - 5), 0.);
  const double pi = std::acos(-1.);
  momentum(i, 0.31, pi - 0.09);
  momentum(j, 0.55, -pi + 0.09); // sqrt(0.24^2 + 0.18^2) = 0.30
}

double value(const std::string& cut) {
  // CalcHEP strips the leading U before calling usrfun.
  return hepcat_calchep::user_observable(cut.c_str(), incoming, outgoing, p, names);
}

void expect(const std::string& cut, double target) {
  const double measured = value(cut);
  if (!(std::abs(measured - target) < 1.e-12))
    throw std::runtime_error(cut + " returned " + std::to_string(measured) +
                             ", expected " + std::to_string(target));
}

void all_pairs() {
  // Make each pair in turn the only one below 0.4. Test both alias orders.
  for (int i = incoming; i < total; ++i) {
    for (int j = i + 1; j < total; ++j) {
      isolate(i, j);
      expect(std::string("dr(") + groups[i] + "," + groups[j] + ")", 0.30);
      expect(std::string("dr(") + groups[j] + "," + groups[i] + ")", 0.30);
    }
  }
}
}

int main() try {
  all_pairs();
  isolate(2, 6); // First photon and last lepton (muon).
  expect("dr(a,l)", 0.30);
  nCompParts[1] = 2;
  if (!(value("dr(a,l)") > 0.4)) throw std::runtime_error("Lepton alias edit ignored");
  std::strcpy(compParts[1][1], "m");
  expect("dr(a,l)", 0.30);
  std::strcpy(compParts[1][1], "E");
  nCompParts[1] = 3;
  expect("dr(lcut,lcut)", std::numeric_limits<double>::max()); // Only one outgoing e.

  std::reverse(names + incoming, names + total);
  std::reverse(groups + incoming, groups + total);
  all_pairs();
  isolate(2, 9);
  expect("dr3_10", 0.30);
  expect("dr10_3", 0.30);
  expect("dr4_5", 0.75);

  double unused;
  for (const char* bad : {"dr", "dr(", "dr(a", "dr(a,)", "dr(,l)", "dr(a,l", "dr(a,l)x",
                          "dr(a,l,j)", "dr(missing,j)", "dr(a,missing)", "dr0_3", "dr1_3",
                          "dr3_3", "dr3_11", "dr3", "dr3_", "dr3_4x", "dr3_4_5"})
    if (hepcat_calchep::madgraph_delta_r(bad, incoming, outgoing, p, unused, names))
      throw std::runtime_error(std::string("Accepted malformed cut ") + bad);
  std::puts("CalcHEP Udr passed all 28 outgoing pairs in both orders, live alias edits and syntax checks.");
  return 0;
} catch (const std::exception& error) {
  std::fprintf(stderr, "%s\n", error.what());
  return 1;
}
