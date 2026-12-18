# CC-01-R034 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Suppose k<sub>min</sub> ≥ c n₀ for a fixed c>0. With independent identically distributed rows, two fixed interior quantiles of the completion time differ by O(√n₀). Here n₀ is the first n at which the expected minimum normalized count reaches one.

## Hypotheses and limits

For a star with one million edges, independent uniform axes and quota 14, the 5th, 50th and 95th percentiles are 275, 318 and 369 for one specified pattern, and 333, 358 and 398 for all nine. Each threshold is certified at two adjacent integers.

## Effect of one row

Replacing a single row changes each count by at most one. After dividing by its quota each coordinate changes by at most 1/k<sub>min</sub>. The minimum of the normalized coordinates is Lipschitz with constant one in the maximum norm. Hence the sum of squared row sensitivities for t independent rows is at most t/k<sub>min</sub>².

## Argument

Resampling a row changes the minimum normalized count by at most 1/k<sub>min</sub>. With a fixed nonempty shared core, condition on core counts. After centering the limit is the maximum of correlated Gaussian coordinates. The quota-dependent lattice and continuous extreme-value regimes belong to independent blocks with no core.

## Checks and comparisons

In the sunflower model m counts supports. A nonempty common core gives shared multinomial fluctuations. The quota transition between the lattice and continuous extreme-value laws requires a zero-size core. The integer calculation separately brackets six quantiles, using outward rounding at every multiplication.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The single-pattern star example uses one common center letter. Conditional independence of the leaves is conditional on the center sequence.
