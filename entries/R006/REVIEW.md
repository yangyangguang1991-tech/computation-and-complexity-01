# CC-01-R006 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Uniformity fails even in the closure of the output laws on every cycle of length 3k with integer k ≥ 2. We also treat paths, trees of radius at most two and positive activities on trees with a private leaf at every vertex.

## Hypotheses and limits

Credit Fairfax-Ball for that C6 bound, the P6 bound and star coronas including the corona of P3. The larger families, strict association and seven-vertex witness require separate comparison. Closure takes limits of fixed rate vectors. Mixing laws changes the model. A classification for all trees remains open.

## From one event to variation distance

If three probabilities have product at most 3<sup>−3k</sup>, their minimum is at most 3<sup>−k</sup>. Total variation dominates the shortfall on the corresponding singleton event. For k = 2 there are five maximal independent sets, consisting of two alternating triples and three opposite pairs. Hence the shortfall is at least 1/5 − 1/9 = 4/45.

## Argument

The three periodic dominating sets have probabilities whose product is at most 3<sup>-3k</sup> by the arithmetic-geometric mean inequality. With m(n)=m(n-2)+m(n-3) starting at 3,2,5, the variation gap is at least 1/m(3k)-3<sup>-k</sup>. At six vertices this recovers 4/45.

## Closure under a fixed law of independent clocks

For a path of length n in vertices, n≤4 permits exact uniformity and n=5 permits approximation only. For n≥6 the uniform maximal-independent-set law gives negative covariance at vertices 1 and 5, which are on the same side of the bipartition. Independent clocks give nonnegative covariance by the bipartite correlation argument. Covariance is a polynomial in the finitely many output probabilities. Its sign constraint therefore persists in the closure. This use of correlation follows the established random sequential adsorption method. The quantitative six-cycle bound of 4/45 is due to Fairfax-Ball. Star and double-star constructions use a different feature of the clock model. For the leaf corona of a tree the target may have arbitrary positive activities.

## Checks and comparisons

Evaluate the product estimate on the six-cycle and compare its gap with the formula for general k. Check separately which claims use trees with attached leaves.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Advancing a clock on one side can only shrink the accepted set on the opposite side. The six-cycle gap 4/45 is a previously known special case.
