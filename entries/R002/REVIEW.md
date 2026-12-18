# CC-01-R002 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fairfax-Ball already gives uniform sampling on cographs by positive exponential rates. We consider activities, equal rates, substitution of modules and arbitrary positive laws on P4.

## Hypotheses and limits

On cographs the target has product activity weights. A general output law must factor across union nodes. The full open simplex claim is specific to P4. The fixed public commit establishes the uniform case.

## Joining two weighted graphs

For a complete join of two nonempty graphs, the first clock selects the side containing the entire output. If the two internal rate sums are A and B, the probability of choosing the first side is A/(A+B). Rescaling all rates on a side leaves the internal order law unchanged. Taking the rate sums proportional to the two partition functions gives the required mixture, provided both internal laws are already realized.

## Argument

At a disjoint union the two outputs are independent. At a join the first clock selects a child proportional to its total rate, independently of the internal order. Assign those totals proportional to child partition functions. Equal rates work precisely when every child works and the ratios of order to number of maximal independent sets agree at each join.

## Rate allocation

At a complete join the child selected by the first clock has probability proportional to the sum of its rates. Multiplying the rates in one child by a common factor changes that sum without changing its internal ranking law. Thus one can assign child probabilities proportional to their total target masses. The uniform cograph case is Fairfax-Ball’s construction. A nonuniform prescription must also satisfy the factorization required at each disjoint union.

## Checks and comparisons

Check that multiplying all rates in one child by a common factor changes the chance of choosing it at a join while preserving the law within that child. At a union, verify independence using disjoint sets of clocks.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Fairfax-Ball gives uniform cograph sampling. The weighted join assigns rates by component partition functions. The inverse on the four-vertex path requires positive probabilities.
