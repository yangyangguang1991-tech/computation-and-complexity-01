# CC-01-R118 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For at most r disjoint pairs per pure component and k-2r remaining sites at full budget, worst variance and second moment have proposed order C₁<sup>k-2r</sup> C₂<sup>2r</sup>/√(1+r).

## Hypotheses and limits

The denominator depends on the number of pairs. Interpolation between the two endpoint constructions alone would not give the uniform upper bound. The same universal reporting model is used throughout.

## The pairing budget

If a component uses h disjoint pairs, exactly k−2h sites remain single. The product of their bounds is C₂<sup>2h</sup>C₁<sup>k−2h</sup>. Increasing h by one multiplies this value by (C₂/C₁)². For the exponential factor alone, when C₂ > C₁ the largest upper envelope over h ≤ r ≤ floor(k/2) occurs at h = r.

## Argument

Pairings may differ across pure components. Constants are independent of k and r. At r=0 the formula gives order C₁<sup>k</sup>, while complete pairing gives C₂<sup>k</sup>/√(1+k/2).

## Checks and comparisons

Substitute no pairs and then the maximum number of pairs. Verify that the constants in the two bounds are uniform over the permitted pair budgets.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The inactive-pair estimate applies on the complementary projection. An odd number of sites leaves one unpaired in a maximum matching.
