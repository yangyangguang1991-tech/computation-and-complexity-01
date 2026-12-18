# CC-01-R058 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For arbitrary bipartite qubit registers and Schmidt spectra the claimed entropy loss of sorted computational pairing is at most log₂(500/251), approximately 0.994241 bits.

## Hypotheses and limits

The arithmetic and the full grid covering are different checks. The entry includes supporting scripts. No independent replay of the entire interval cover or public Lean development is claimed.

## From coefficient inequalities to entropy

If each local inequality is 251Q_i ≤ 500N_i and the expansion coefficients are nonnegative, multiplication by these coefficients and summation preserves the inequality. For positive totals Q and N it gives log₂(Q/N) ≤ log₂(500/251). This last operation requires the purity normalization to be common to the two expansions.

## Argument

The desired purity comparison follows by summing the inequalities 251Q≤500N with nonnegative spectral coefficients. The recorded grid has 96,352 + 8,576 + 1,968 = 106,896 nodes. The endpoint and leaf arguments matter beyond the small-rank estimates.

## Checks and comparisons

The supplied grid verifier and independent arithmetic test cover specific reductions of the approximation problem. The E27 source record also discusses a formalized bound and a separate numerical estimate. This approximation leaves the zero-gap question open.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Splitting at the largest power of two yields the recurrence. Integer grid spacings divide 240. The bound allows strictly positive approximation error.
