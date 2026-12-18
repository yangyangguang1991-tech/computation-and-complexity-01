# CC-01-R016 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For center cost a, original weight t, wing weights b<sub>i</sub> and sum S, the sharp increment is max(a,S-min(t,b<sub>1</sub>,...,b<sub>d</sub>)). Ordered stretches with core positions and clique expansions have weighted equality.

## Hypotheses and limits

Arbitrary words refer to this ordered construction. Integral certificates assume integral input. Negative target coordinates require additional nonnegativity rows. General graph stretching is outside the equality claim.

## Gluing over a binary state

Suppose two nonnegative integer tables have the same counts m₀,m₁ on a shared bit. For each bit value, order the two lists of occurrences and match equal positions. The resulting table has the original marginals. Empty lists cause no division by zero. Iterating this argument along a chain is legitimate because a new table intersects the preceding union only in the shared state.

## Argument

Multiply the wings to recover the old commutation signs. Local five-cycle marginals glue along shared binary states. Integral flow decomposition yields at most 6d+2 terms for H<sub>d</sub> with word CS<sup>d</sup>C and 2N+2 for general words on N=3d+q unexpanded vertices.

## What an integral certificate counts

The bound 2N+2 counts covering terms for a nonnegative objective. Negative coordinates require separate nonnegativity rows. For an integral objective, verify each local dual and the conservation equations, eliminate the auxiliary quantities, and compare the resulting cost with the proposed independent-set weight. Equality is a certificate independent of a solver’s optimality flag. Validate a rational distribution before sampling it. The proof by gluing and the proof using the ordered structure have different sufficiency arguments.

## Checks and comparisons

Check consistency on every shared binary marginal before decomposing the flow. For an integer certificate, add up the multiplicities and reconstruct every vertex weight.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Three factors anticommute with the center and commute with remaining wings. The nine-vertex word and its eighteen-vertex clique expansion have different counts.
