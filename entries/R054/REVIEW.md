# CC-01-R054 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed 0 < ω < 3/4, let w = floor(ωn). Under the uniform distribution on Pauli strings of weight at most w, the minimum number of product measurements for mean miss probability at most δ is Θ(3<sup>w</sup> log(1/δ)) when δ tends to zero and δ ≥ n<sup>−C</sup> for a fixed C > 0.

## Hypotheses and limits

The bound concerns average coverage. It requires the stated polynomial window for the error. It does not determine the zero-error optimum.

## From the top layer to the mean

Let a<sub>j</sub> = C(n,j)3<sup>j</sup>. For j ≤ w the ratio a<sub>j−1</sub>/a<sub>j</sub> is at most w/[3(n−w+1)]. Its limit is less than one precisely for ω < 3/4. If ρ < 1 bounds these ratios, then ∑<sub>j≤w</sub> a<sub>j</sub> ≤ a<sub>w</sub>/(1−ρ). Thus a mean miss probability δ forces the top-layer miss probability to be at most δ/(1−ρ).

## Argument

Successive layer sizes have downward ratio tending to ω/(3(1-ω)), strictly below one. The top layer thus keeps constant mass. Random K-row failure on a particular top word is at most exp(-K/3<sup>w</sup>).

## Checks and comparisons

Check that the downward layer ratio is below unity in the stated range of the density. Separate the necessity argument on the top layer from the random construction.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The logarithmic comparison uses a polynomial error window. Zero failure probability is outside that window.
