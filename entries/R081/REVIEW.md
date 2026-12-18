# CC-01-R081 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Three large aggregate budgets and the naive cuts alone need not suffice. We give restricted criteria when all cross-list pairs are coordinatewise comparable or all are crossed.

## Hypotheses and limits

The matching necessity uses ε≤c0/√(D) along with the uniform small-error assumption. Comparable-list necessity has an additive D<sup>6</sup> term. These are not matching bounds for arbitrary mixed lists or all fixed gaps.

## Comparable and crossed pairs

If both coordinates of one item are no larger than those of another, their pair weight equals the smaller product. For a crossed pair with u<sub>i</sub> < u<sub>j</sub> and v<sub>i</sub> > v<sub>j</sub>, the weight is u<sub>i</sub> v<sub>j</sub>. For positive coordinates this is strictly below each individual product. Summation of separate individual capacities cannot capture that loss.

## Argument

Comparable pairs satisfy (u<sub>i</sub>-u<sub>j</sub>)(v<sub>i</sub>-v<sub>j</sub>)≥0 and crossed pairs satisfy the reverse inequality. Directions can vary by pair. A counterexample at ε=1/D passes the naive cuts. The crossed sufficient condition uses Phi≥C T.

## Comparison of heterogeneous lists

The guarantees for identical lists of budgets and those requiring a specific crossing or cut condition have different hypotheses. A scalar total of transmitted dimensions need not encode those conditions. Any extension to incomparable lists must keep track of which side can realize each operation.

## Checks and comparisons

Classify each pair of senders using the sign of the product of the two coordinate differences. Check the naive cuts and the crossed constraints on the same instance.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The comparable-list proof separates allocation from covariance and spectral truncation. Removing the additive sixth power of dimension requires the small-error condition.

## Scope of the comparison

The short-seed comparison uses [the theorem in R075](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/blob/v1.0.0/entries/R075/papers/0005/main.pdf) with logarithmic exponent 7/5. Completing the square bounds the quadratic correction below by −1/32. It does not reduce the order of the likelihood remainder.
