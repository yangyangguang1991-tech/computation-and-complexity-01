# CC-01-R021 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For a fixed finite state ρ and k > 0, a bound C t<sup>−k</sup> on the fractional chromatic number at every positive threshold t and every tensor power is equivalent to membership of the one-copy vector of powered absolute Pauli expectations in STAB. If the bound holds, one may take C = 1.

## Hypotheses and limits

At a fixed positive threshold the type reduction and error constants are finite. Algebraic degrees can be unbounded across examples. There is no efficiency guarantee or claim of unbounded degree for a single fixed rational input.

## Tensoring a commuting-set law

Draw a commuting set independently in each copy. All tensor products drawn from the Cartesian product commute, since every local commutator vanishes. The inclusion probability of a label is the product of its local inclusion probabilities. If these dominate the powered expectations, a threshold t gives inclusion probability at least t to the same power. Dividing the law by this lower bound gives a fractional cover.

## Argument

Independent draws of commuting sets give the easy direction. In the reverse direction integrate threshold layers at s>k and use separate copies at divergent prefixes so that the first disagreement determines commutation. A one-copy violation amplifies exponentially. Send s down to k.

## Commutation at the first difference

Two tensor products commute when the product of their local commutation signs is positive. In the prefix construction the first difference occurs at a shared coordinate and all later letters occupy disjoint coordinates. The sign of the first difference therefore decides commutation. When comparing a fixed type with sampling without replacement, count all possible site assignments. The resulting reciprocal-length error is a statement for that fixed type, with no uniformity in a growing type length.

## Checks and comparisons

For two distinct words, locate their first different symbols and compute the commutation sign. In the integral estimate, check the strict exponent inequality needed for convergence.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The argument first works above the endpoint and then passes to the limit. The rational family and the single computable state have different quantifiers.
