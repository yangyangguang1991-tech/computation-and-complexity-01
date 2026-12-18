# CC-01-R003 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The gain is the supremum over distinct unital qubit channel pairs of the ratio of assisted to unassisted one-shot bias at equal priors. For depolarizing visibility v it is max(1,3v/2).

## Hypotheses and limits

For (1,1/2,1/2) a partially entangled input achieves Q<sup>2</sup> = 16/15 while the Bell branch is 1. Hall's Werner calculation is separate prior work. Individual pairs may have smaller gains.

## Visibility threshold

For the identity and complete depolarization the difference on a pure input has trace norm one. On half of a maximally entangled pair the difference has eigenvalues 3/4 and −1/4 with multiplicities one and three. Depolarizing the reference at visibility v multiplies this traceless difference by v. This realizes 3v/2. Ignoring the reference gives one, with equality of these two lower bounds at v = 2/3.

## Argument

For Pauli singular values a ≥ b ≥ c let δ = a<sup>2</sup>+b<sup>2</sup>-1. Compare 1 and (a+b+c)/2 with the rank-two term Q when δ is positive. Here Q<sup>2</sup> = 4a<sup>2</sup> b<sup>2</sup>/(4a<sup>2</sup> b<sup>2</sup>-δ<sup>2</sup>). Signed singular value reduction leads to the identity versus complete depolarization.

## Noise placement and feasible probes

The Bell-input expression follows from the Werner-state calculation. Convexity of the normalized difference on the sign cube bounds all two-qubit probes. A variable background spectrum with an ideal idler ranges over a different set from a fixed noisy ancillary channel. In particular, a pure optimizer before imposing the image constraint need not belong to its feasible set.

## Checks and comparisons

Hall, equation (16) and the Werner example, gives the familiar visibility factor 3v/2 under its own marginal convention. The gain defined here optimizes the assisted bias ratio for the same channel pair.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The two-axis envelope includes the endpoint with value one and a nonpositive derivative. The anisotropic example gives a squared ratio of 16/15.
