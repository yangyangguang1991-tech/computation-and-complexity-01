# CC-01-R075 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed small error, 2 ≤ k ≤ D classical labels and a uniform public seed with R values, the bounds agree in order when k<sup>4</sup> R ≤ D<sup>3</sup> or R ≥ √(k). The best admissible low-overlap dictionary achieves order D/log D.

## Hypotheses and limits

A lower bound for every admissible dictionary and an upper bound for a suitably designed dictionary have different quantifiers. The intermediate regime remains open.

## Comparing the two parameter ranges

For positive k and R the conditions k⁴R ≤ D³ and R ≥ √k overlap precisely when k<sup>9/2</sup> ≤ D³, or k ≤ D<sup>2/3</sup>, if R varies continuously. Integer seed counts additionally require a feasible integer in the resulting interval. Neither range can be extrapolated to every pair (k,R) from the other.

## Argument

For k=D and R=1 at fixed admissible error, paper 0005 gives a lower bound of order D<sup>3/5</sup>/(log D)<sup>7/5</sup>. The paired construction gives an upper bound of order D<sup>2/3</sup>. The exponents do not match.

## Checks and comparisons

Evaluate all three terms at k=D and one public seed. Test the computational basis on a state and its dephased version to identify the information it loses.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The two seed factors coincide for uniform seeds. The Frobenius comparison uses powers two thirds. The separate truncation proof uses square roots.

## Scope of the seed bound

The single-copy short-seed proof gives the term D<sup>3/5</sup> / (B<sup>2/5</sup> (log D)<sup>7/5</sup>), where B is the square of the sum of the square roots of the seed probabilities. For k=D and one seed, inserting a logarithmic loss of only 1/5 in the denominator would leave a remainder majorant growing as (log D)<sup>6</sup>. The sharper estimate remains unproved. A collision in the block protocol requires both equal settings and equal outcomes.
