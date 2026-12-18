# CC-01-R048 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For ternary tables the claimed upper limit of R/O is below 1.26 and the lower limit of O/M exceeds 1.15. R is the expected-target budget for sampling without replacement, O the optimal budget and M the counting relaxation.

## Hypotheses and limits

The median error has a variational upper bound. Decimal estimates such as 0.233 require interval certification before use as sharp bounds. The exact numerical value of the variational exponent remains open.

## Order of the two limits

For a fixed request of size j, K uniform ternary rows give hit probability 1−(1−3<sup>−j</sup>)<sup>K</sup>. If j tends to infinity and K/3<sup>j</sup> tends to a finite c, logarithmic expansion gives the limit 1−exp(−c). For bounded j the original binomial expression must be kept. The two regimes cannot be identified through this limit.

## Argument

The variational reduction first sends both the selected and omitted coordinate counts to infinity, then the row multiplier to infinity. The ternary construction improves the independent-row exponent in that order of limits.

## Checks and comparisons

Keep the order of the three limits explicit. Compare the exponent of the ternary construction and that of independent rows at the same row multiplier.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The rank-price comparison fixes positive t. The numerical upper bounds approach the limit from above. The rational half-probability case has a one-sided conclusion.
