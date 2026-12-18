#include "qed_loop_plan.hpp"

#include <array>
#include <limits>
#include <stdexcept>

namespace hepcat::qed_loop {
namespace {

constexpr unsigned width = std::numeric_limits<mask>::digits;
constexpr mask bit(unsigned i) { return mask{1} << i; }
constexpr mask first(mask m) { return m & (mask{} - m); }
constexpr bool single(mask m) { return m && m == first(m); }

unsigned count(mask m) {
    unsigned n = 0;
    for (; m; m &= m - 1) ++n;
    return n;
}

struct labels {
    mask source = 0, sink = 0, neutral = 0;

    explicit labels(const std::vector<leg>& legs) {
        if (legs.size() > width) throw std::invalid_argument("QED leg mask is too narrow");
        for (unsigned i = 0; i < legs.size(); ++i) {
            switch (legs[i]) {
            case leg::electron: source |= bit(i); break;
            case leg::positron: sink |= bit(i); break;
            case leg::photon: neutral |= bit(i); break;
            default: throw std::invalid_argument("Unknown QED leg");
            }
        }
    }
    mask all() const { return source | sink | neutral; }

    // An open tree with no charged leaves can only be one external photon.
    leg type(mask m) const {
        if (!m || (m & ~all())) throw std::invalid_argument("Invalid rooted tree mask");
        if (!(m & (source | sink)) && !single(m))
            throw std::invalid_argument("No QED tree with only photons");
        int charge = int(count(m & source)) - int(count(m & sink));
        switch (charge) {
        case 1: return leg::electron;
        case -1: return leg::positron;
        case 0: return leg::photon;
        default: throw std::invalid_argument("A QED tree can have only one free end");
        }
    }
};

int flow(edge e) {
    switch (e) {
    case edge::photon: return 0;
    case edge::forward: return 1;
    case edge::backward: return -1;
    }
    throw std::invalid_argument("Unknown QED link");
}

class enumerate {
    const labels ids;
    const std::function<void(const cycle&)>& emit;
    const bool amputate;
    struct tree { mask leaves; int charge; };
    std::array<tree, width> parts{};
    cycle path;

    // At an incoming electron end, outgoing flow minus incoming flow is
    // +1, and at a positron end it is -1. A neutral tree requires two
    // charged links with the same flow. This leaves no choices after the
    // first link is fixed, and prunes inadmissible cyclic orders early.
    void order(unsigned at, unsigned which, mask unused, int incoming,
               int initial, bool closed) {
        const tree& t = parts[which];
        const int outgoing = incoming + t.charge;
        if (outgoing < -1 || outgoing > 1 || (!outgoing && !incoming)) return;
        path.blocks[at] = t.leaves;
        path.links[at] = outgoing > 0 ? edge::forward :
                         outgoing < 0 ? edge::backward : edge::photon;
        if (!unused) {
            if (outgoing != initial) return;
            // For a mixed cycle, reading the same labelled path in reverse
            // and reversing every arrow gives the same contraction.
            if (!closed && at > 1 && first(path.blocks[1]) > first(path.blocks[at])) return;
            emit(path);
            return;
        }
        for (unsigned j = 0; j < path.blocks.size(); ++j) {
            if (!(unused & bit(j))) continue;
            order(at + 1, j, unused ^ bit(j), outgoing, initial, closed);
        }
    }

    void cycles(unsigned n) {
        if (n < 2) return;
        if (n == 2 && amputate && (single(parts[0].leaves) || single(parts[1].leaves)))
            return;
        unsigned start = 0;
        bool closed = true;
        for (unsigned j = 0; j < n; ++j) {
            if (parts[j].leaves & bit(0)) start = j; // quotient by rotation
            if (parts[j].charge != 0) closed = false;
        }
        if (closed && n % 2) return; // charge conjugation
        path.blocks.resize(n);
        path.links.resize(n);
        const mask unused = (~mask{} >> (width - n)) ^ bit(start);
        if (closed) {
            // Traverse along the electron flow. Permutations include both
            // orientations for n>2, and just one for a two-vertex bubble.
            order(0, start, unused, 1, 1, true);
        } else {
            // In a two-vertex bubble the photon is the last link. Fixing
            // its position removes the symmetry of the two parallel links.
            order(0, start, unused, 0, 0, false);
            if (n > 2) {
                order(0, start, unused, 1, 1, false);
                order(0, start, unused, -1, -1, false);
            }
        }
    }

    // A new part is created only by its first label. This visits every
    // unordered partition once. Attach photons to charged trees, or give
    // each its own position on the cycle. No partition list is stored.
    void photons(mask left, unsigned n, unsigned charged_trees) {
        if (!left) { cycles(n); return; }
        const mask x = first(left);
        parts[n] = {x, 0};
        photons(left ^ x, n + 1, charged_trees);
        for (unsigned j = 0; j < charged_trees; ++j) {
            parts[j].leaves |= x;
            photons(left ^ x, n, charged_trees);
            parts[j].leaves ^= x;
        }
    }

    // A partial block may temporarily have more than one unmatched end.
    // Prune only if too few opposite charges remain to bring it to ±1.
    static int excess(int charge) { return charge > 1 ? charge - 1 : 0; }

    void charged(mask left, unsigned n, int need_e, int need_p, int e, int p) {
        if (need_e > e || need_p > p) return;
        if (!left) { photons(ids.neutral, n, n); return; }
        const mask x = first(left);
        const int q = (x & ids.source) ? 1 : -1;
        if (q > 0) --e;
        else --p;
        parts[n] = {x, q};
        charged(left ^ x, n + 1, need_e, need_p, e, p);
        for (unsigned j = 0; j < n; ++j) {
            const int old = parts[j].charge;
            const int next = old + q;
            const int de = excess(-next) - excess(-old);
            const int dp = excess(next) - excess(old);
            parts[j] = {parts[j].leaves | x, next};
            charged(left ^ x, n, need_e + de, need_p + dp, e, p);
            parts[j] = {parts[j].leaves ^ x, old};
        }
    }

  public:
    enumerate(const std::vector<leg>& legs, const std::function<void(const cycle&)>& callback,
              bool amputate_external)
        : ids(legs), emit(callback), amputate(amputate_external && legs.size() > 2) {
        if (!emit) throw std::invalid_argument("Missing QED cycle callback");
        const int e = int(count(ids.source)), p = int(count(ids.sink));
        if (e != p || legs.size() < 2 || (!e && legs.size() % 2)) return;
        path.blocks.reserve(legs.size());
        path.links.reserve(legs.size());
        charged(ids.source | ids.sink, 0, 0, 0, e, p);
    }
};

} // namespace

leg block_type(const std::vector<leg>& legs, mask block) { return labels(legs).type(block); }

void for_each_cycle(const std::vector<leg>& legs,
                    const std::function<void(const cycle&)>& emit,
                    bool amputate_external) {
    enumerate(legs, emit, amputate_external);
}

int fermion_sign(const cycle& plan, const std::vector<leg>& legs) {
    const labels ids(legs);
    const auto n = plan.blocks.size();
    if (n < 2 || n > legs.size() || n != plan.links.size())
        throw std::invalid_argument("Invalid QED cycle size");

    // Insert a matched source and sink at the ends of two lists. Their
    // combined sorting parity is the parity of the final pairing. Counting
    // earlier labels instead of later labels changes both parities equally.
    int sign = 1;
    mask seen = 0, sources = 0, sinks = 0;
    auto match = [&](mask e, mask p) {
        const auto parity = count(sources & (e-1)) + count(sinks & (p-1));
        if (parity % 2) sign = -sign;
        sources |= e;
        sinks |= p;
    };
    std::array<mask, width> head{}, tail{};
    for (unsigned i = 0; i < n; ++i) {
        const mask m = plan.blocks[i];
        const leg type = ids.type(m);
        if (seen & m) throw std::invalid_argument("Repeated external leg");
        seen |= m;
        const int incoming = flow(plan.links[(i+n-1)%n]);
        const int outgoing = flow(plan.links[i]);
        const int charge = type == leg::electron ? 1 : type == leg::positron ? -1 : 0;
        if (outgoing-incoming != charge || (!incoming && !outgoing))
            throw std::invalid_argument("Incompatible charged ends at a QED vertex");
        mask a = m & ids.source, b = m & ids.sink;
        while (a && b) {
            match(first(a), first(b));
            a ^= first(a);
            b ^= first(b);
        }
        head[i] = a;
        tail[i] = b;
    }
    if (seen != ids.all()) throw std::invalid_argument("Incomplete QED cycle");
    for (unsigned i = 0; i < n; ++i) {
        if (!head[i]) continue;
        const bool forward = plan.links[i] == edge::forward;
        auto j = i;
        do { j = forward ? (j+1)%n : (j+n-1)%n; } while (!tail[j]);
        match(head[i], tail[j]);
    }
    return sign;
}

} // namespace hepcat::qed_loop
