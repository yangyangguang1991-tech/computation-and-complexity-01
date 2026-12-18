# CC-01-R067 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The fixed product-Pauli testing coefficient at the maximally mixed state is √(28<sup>n</sup>-1), while the tomography design value is 10<sup>n</sup>-1. Fixed, limited-public-seed and adaptive tests have different converses.

## Hypotheses and limits

For a general full-rank target σ the local assertion assumes ε≤10<sup>-8</sup> times its least eigenvalue. The bound cannot be continued to a singular target at fixed error.

## The squared reciprocal sum

At weight j there are C(n,j)3<sup>j</sup> labels with reciprocal inclusion probability 3<sup>j</sup> under uniform product settings. Squaring before summing gives ∑<sub>j≥1</sub> C(n,j)27<sup>j</sup> = 28<sup>n</sup>−1. Taking the square root gives the indicated testing coefficient. Summing without squaring instead gives 10<sup>n</sup>−1.

## Argument

Testing uses a sum of squared reciprocal information coefficients. Anticommuting directions generate a Euclidean ball because the square of their linear combination is scalar. Commuting directions with identical coefficient data need a separate positivity argument.

## Checks and comparisons

Square a real linear combination of the anticommuting directions and verify cancellation of cross terms. Check which reciprocal information weights are squared in the testing criterion.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The full-rank local proof includes the Gaussian norm comparison, minimax step and likelihood bound. The sparse example only needs separation strictly above twice the error.
