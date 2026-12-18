# CC-01-R114 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For a universal all-state unbiased matrix report from a separable one-copy measurement, random Pauli sampling minimizes the worst variance over norm-one Hermitian tests. The value equals 3<sup>k</sup> through k=2 and exceeds it for k≥3.

## Hypotheses and limits

Fix the report before the observable, and choose the observable independently of records. Input separability and measurement separability are different. The counterexample addresses the extension to general observables. Single-Pauli formulas remain intact.

## The single-site estimator

Choose one of X,Y,Z uniformly and observe its sign b. For a qubit with Bloch vector r the report (I+3bP)/2 has expectation (I+∑ r<sub>P</sub> P)/2. This equals the state for every r. Tensoring the local measurement and reconstruction maps preserves the identity map on a Pauli basis and therefore on every input matrix.

## Argument

For the equal classical mixture of 000 and 111 take u=3/40 in the witness. The mean vanishes and 27+18u-120u<sup>2</sup>=1107/40. The separate pure product example has a nonzero mean. The general second-moment estimate is (13/4)<sup>k</sup>.

## Checks and comparisons

Compute the mean separately for the mixture and the pure product state. Substitute u=3/40 and subtract the square of the mean when converting the second moment to variance.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The involution has trace zero and squared trace moment eight. Variance subtracts the squared mean from the second moment.

## Input classes

For k≥3 each class exceeds its common benchmark. A fixed second moment is linear in the input density matrix. Its supremum over pure products therefore agrees with that over their convex hull. Variance also subtracts the squared mean.
