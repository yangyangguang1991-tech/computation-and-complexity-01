# CC-01-R115 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For pure product and fully separable inputs the proposed kth root limit for both variance and second moment is C=a+9/(4a), a=(11-√(13))/4, approximately 3.065741454.

## Hypotheses and limits

A root limit and even matching order up to constants allow a finite-k value different from C<sup>k</sup>.

## Evaluating the base

For a = (11−√13)/4, rationalization gives 9/(4a) = 9(11+√13)/108. Addition gives C = (22−√13)/6. Since √13 < 4, this constant is greater than three. Any fixed polynomial loss in k has kth root converging to one and does not change this base.

## Argument

Signed matrices on a single Hamming layer first gave a lower bound of order C<sup>k</sup>/k<sup>2</sup>. A bound at r=0 removes this polynomial loss. Both statements concern the common universal unbiased-report model.

## Checks and comparisons

Compare the exponential base and the polynomial factors under the same unbiasedness requirement. Specialize the uniform pair bound to zero pairs.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The single layer proves the root limit. The enclosed pairing proof at zero paired sites gives the stronger order.
