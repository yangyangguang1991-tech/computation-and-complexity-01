# CC-01-R091 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For finite alphabets, symmetric targets, semi-honest parties, private coins and no shared setup, feasibility including equality at the error threshold is Turing decidable for rational or real algebraic input and a given worst-case round cap.

## Hypotheses and limits

Arbitrary real parameters need exact real comparisons. There is no unbounded-round or efficient-algorithm claim. For zero messages and a fair common target, allowing disagreement costs √(2)-1, forced agreement costs 1/2 and a preshared fair bit costs zero.

## Closed error constraints

For probability vectors p and q on a finite alphabet, total variation at most ε is equivalent to the existence of real numbers z<sub>i</sub> satisfying z<sub>i</sub>≥p<sub>i</sub>−q<sub>i</sub>, z<sub>i</sub>≥q<sub>i</sub>−p<sub>i</sub> and ∑_i z<sub>i</sub>≤2ε. Necessity follows by taking absolute differences. Conversely every feasible z dominates those differences componentwise. These non-strict inequalities include the boundary ε exactly. When p and q are polynomial expressions in protocol and simulator probabilities, the resulting constraints are semialgebraic. The finite alphabet bound is essential to turning them into a finite decision problem.

## Argument

At each step the proposed compressed alphabet has size at most max(n,p)+(n+p)d+np(d+2). Preserve honest outputs and the same pair of simulators by reweighting all three masses together. Finite trees lead to a real closed field decision problem.

## Checks and comparisons

For independent Bernoulli outputs with probabilities x and y of one, the common mass with the ideal fair diagonal law is min(xy,1/2)+min((1-x)(1-y),1/2). Cauchy-Schwarz gives √(xy)+√((1-x)(1-y)) at most one. The maximum capped sum occurs at x=y=1/√(2), giving error √(2)-1. Forced agreement with independent coins forces a constant output.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The finite branching result assumes standard Borel messages and a fixed worst-case ceiling. Real quantifier elimination addresses feasibility at that ceiling.
