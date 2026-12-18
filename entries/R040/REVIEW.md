# CC-01-R040 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

With one-step memory the four-row minimax single-word miss probability is 193/336. With two-step memory the guaranteed completion times are 0 for no edges, 15 for nonempty bipartite graphs and 30 at chromatic number three. At four or more colors there is no finite uniform guarantee.

## Hypotheses and limits

Stations are independent, the rules are time homogeneous and initialization is uniform stationary. Multiple closed classes are allowed. Absence of a deterministic deadline permits eventual coverage.

## Four observations of a fixed word

Starting both sites uniformly and independently makes the target mass 1/9. If p<sub>j</sub> denotes the return probability at lag j from the target, inclusion-exclusion gives hit probability [4−3p₁−2p₂−p₃+2p₁²+2p₁p₂−p₁³]/9. The specified kernels give p₁ = 0, p₂ = 9/392 and p₃ = 679/5488. Substitution tests the proposed miss probability directly.

## Argument

The one-step check uses (C+C<sup>2</sup>)/2 and (3I+11C)/14. For two steps, cycle decomposition and axis relabeling leave 28 representatives. Among 406 pairs, 44 have a finite deadline. The compatibility graph below 30 is bipartite.

## Checks and comparisons

The four-step rational comparison gives a gain of 1/112 over 7/12. Separate the 28 stationary representatives from the 28 rectangles used in the short-horizon proof.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The endpoint uses zero radial parameter and maximal absolute skew. Nine flow rows and three marginals have rank at most eleven.
