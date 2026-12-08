// Each generated tape word sequence contains an opcode, its operand count and its operands.
// Addition and multiplication read previous tape slots, integer powers also carry an exponent.
// Chains encode their endpoints and momentum masks. A propagator stores its momentum mask
// and mass. The row header stores the ordered permutation groups and the projection rules.
#pragma once
namespace qed_rate {
enum class Opcode : int { constant, add, multiply, power, chain, invariant, dot };
}
