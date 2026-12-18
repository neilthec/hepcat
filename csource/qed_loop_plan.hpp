#pragma once

#include <cstdint>
#include <functional>
#include <vector>

namespace hepcat::qed_loop {

// All legs are incoming. Bit i of a mask labels legs[i].
enum class leg { electron, positron, photon };
using mask = std::uint64_t;
enum class edge { forward, backward, photon };

// Each vertex carries one rooted tree whose external legs are blocks[j].
// links[j] joins vertex j to (j+1) modulo the cycle length. A forward
// electron flows in that order, a backward electron in the reverse order.
struct cycle {
    std::vector<mask> blocks;
    std::vector<edge> links;
};

// The net charge fixes the free end. A photon-only tree is a singleton.
// Empty, out-of-range or impossible rooted trees throw invalid_argument.
leg block_type(const std::vector<leg>& legs, mask block);

// Stream distinct connected cycles, with no tadpoles or odd closed
// charged loops. The callback reference is valid only until it returns.
// Amputation omits a bubble on an external leg of a higher-point function.
void for_each_cycle(const std::vector<leg>& legs,
                    const std::function<void(const cycle&)>& emit,
                    bool amputate_external = true);

// Each block pairs its sources and sinks in input order, leaving the
// last excess leg for the cycle. This returns the sign of the resulting
// global pairing. A closed charged loop has a separate minus sign.
int fermion_sign(const cycle& plan, const std::vector<leg>& legs);

} // namespace hepcat::qed_loop
