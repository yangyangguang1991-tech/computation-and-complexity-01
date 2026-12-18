# CC-01-R108 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Let B=2<sup>m</sup> with m sufficiently large and length free. Detect through s and hit targets with weight at most k. For fixed 3k≤s<4k the stated maximum is B/2+2<sup>w(k-floor(s/4)-1)</sup>-1 with w=1 for flips and w=2 for full Pauli errors.

## Hypotheses and limits

A single map is scored by its nonzero targets. For a family of maps the covered set is their union after binary linear identification of the target spaces. Length is free.

## Covering by a family of maps

Each check map may hit a different subset of the common target space. Covering means that the union contains every nonzero target. The identifications must be binary linear isomorphisms. In the range 3k ≤ s &lt; 4k, the required number of maps is unbounded with the dimension. A permutation fixing zero may destroy the additive obstruction.

## Argument

At s=6 and k=2 the exponent in the added term vanishes and the bound is B/2 in both models. At s≥4k the proposed order is B<sup>1/floor(s/(2k))</sup>. At s=8,k=2 this becomes a square root.

## Checks and comparisons

Here w=1 describes binary translations and w=2 describes Pauli syndromes. The target is a specified subspace. The code length is free.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The half-space construction may choose the length and add commuting tails. The fixed-length optimization is a separate problem.
