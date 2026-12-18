# CC-01-R018 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For each finite nonempty graph a single even exponent suffices simultaneously for all nonnegative weights. Four suffices for four-colorable graphs.

## Hypotheses and limits

The sufficient real bound, an even integer choice and the minimum quantum exponent are different. Tightness of the edge relaxation need not imply quantum tightness. A second Hamiltonian approximation error remains.

## Rounding a half-integral vector

For an edge-feasible vector with coordinates 0, 1/2 and 1, every neighbor of a unit coordinate is zero. Include all unit coordinates and choose one of four color classes uniformly on the half-integral support. The result is independent, with inclusion probabilities equal to the coordinate squares. For a convex decomposition into such vectors, Jensen’s inequality makes the average inclusion probabilities at least the squares of the original coordinates.

## Argument

Squared Pauli expectations x satisfy the edge relaxation. Random half-integral rounding preserves their means. Keep the ones and sample an independent set on the halves by fractional coloring. For p≥1 and 2<sup>p</sup> at least the fractional chromatic number this dominates x<sup>p</sup> by convexity. An even choice is 2 max(1,ceil(log2 n)).

## Which exponent is controlled

The edge relaxation controls powers of squared expectations. Raising a squared expectation to p corresponds to exponent 2p on its absolute value. A fixed graph admits a finite threshold. This argument gives no single finite exponent valid across all dimensions as the expectation threshold tends to zero. Tensor-product commutation takes parity of the local symplectic pairings. It must be distinguished from both the lexicographic product and the disjunctive product.

## Checks and comparisons

Check the scaling from the exponent on a Pauli expectation to the exponent on its square. On the complement of the seven-cycle, compare the exact witness with the bound obtained from edge inequalities alone.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

For the seven-anticycle, the first working positive integer power is three and the first even one is four. The edge relaxation has a separate sharpness question.
