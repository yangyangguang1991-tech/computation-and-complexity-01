# CC-01-R107 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed order and the specified random starting ensemble, uniform admissible deletion and exhaustive best deletion each have a proposed two-point stopping law on adjacent ranks.

## Hypotheses and limits

Among reachable inclusion-maximal endpoints, the optimized deletion rule retains as many independent checks as possible. The rank law depends on the field, starting rank and critical subsequence.

## Deleting an independent check

For a full-row-rank linear check matrix over a field of order q, deletion of one row reduces the rank by exactly one. Rank-nullity increases the kernel dimension by one and multiplies its size by q. The selection law for the deleted row may change admissibility probabilities but cannot change this factor.

## Argument

Deleting one independent check multiplies size by q. In the binary case the critical rank is near log₂(D/ln D). Retaining one extra check gives a smaller maximal extension. Under fixed t the typical optimized order is 2<sup>n</sup> ln(n)/n<sup>2t</sup>.

## Checks and comparisons

Check how the size changes when a deleted check is independent. Compare the stopping condition on the two neighboring ranks at the proposed threshold.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Uniform deletion starts at the prescribed rank. Optimal deletion has its own starting interval and a purity factor in the stopping probability.
