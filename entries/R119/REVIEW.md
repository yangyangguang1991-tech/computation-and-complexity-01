# CC-01-R119 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The bounds are C₁<C₂<C₃ and 3.0659938<C∞<3.1897693274. The three-qubit example alone exceeds the certified upper endpoint of C₂.

## Hypotheses and limits

The six-site witness bounds the unrestricted base from below. Increasing witness values do not imply C₃<C₄ or C₅<C₆, nor do they determine C₆ exactly.

## Enumerating the local records

There are six local signed Pauli eigenstates. For ordered records of lengths three through six the total is 216+1296+7776+46656 = 55944. If a certified lower endpoint for a three-site witness exceeds the two-site upper endpoint, monotonicity of the block-size maximum gives the strict comparison independently of any four-site optimizer.

## Argument

The direct computation enumerates 6<sup>3</sup>+6<sup>4</sup>+6<sup>5</sup>+6<sup>6</sup>=55,944 records. Integer and rational lower comparisons are distinct from the rational spectral check of the geometric-mean argument, which uses both row and column constraints.

## Checks and comparisons

The independent direct enumeration uses 55,944 records. Bounds for individual block sizes and the unrestricted exponent have different quantifiers.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Integer and rational comparisons establish a lower bound from six sites and an unrestricted upper bound. They do not prove a strict increase at every block size.
