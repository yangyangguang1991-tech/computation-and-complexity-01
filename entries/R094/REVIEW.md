# CC-01-R094 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

On 2N bits let the minority label occupy m+1≤13 weights with m<N. The proposed exact N-query cases have weights N-m,N-m+2,...,N+m. Each different fixed offset set can attain equality at most at 2m lengths.

## Hypotheses and limits

The sufficiency construction comes from the earlier proof included with this entry. The full set of exclusions through m=12 has not received an independent replay here. Both labels may be interchanged consistently.

## Counting the minority weights

The progression from N−m to N+m in steps of two has m+1 members and is invariant under w ↦ 2N−w. For 2N = 40 and m = 12 the endpoints are 8 and 32. Replacing 10 and 30 by 9 and 31 preserves reflection symmetry but breaks the common parity of the progression. Clearing denominators gives a polynomial in the number of backward steps already taken and the nonnegative number of additional steps remaining. A direct expansion from the factors has 804, 776, 748 and 15 nonzero power-basis terms in the four indicated cases. The coefficient checks convert the binomial-basis certificate back to the power basis. The synthesis calculation propagates the polynomial Gram matrix.

## Argument

For 40 bits and m=12 the weights are 8,10,...,32. Replacing 10 and 30 by 9 and 31 preserves symmetry but loses the progression. The finite-difference exclusions give necessary filters.

## Checks and comparisons

Count the layers in the arithmetic progression, then repeat the finite-difference tests after the symmetric swap. Identify which restrictions go beyond reflection symmetry.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The exceptional-length bound uses noninterleaving layouts and even total functions. The grid digest refers to the supplied direction file.
