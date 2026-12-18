# CC-01-R120 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fix b and allow up to b-1 exceptional sites. If the remaining blocks form g=o(k) independently permutation-symmetric groups, the proposed worst-risk base stays C<sub>b</sub> even with intergroup entanglement.

## Hypotheses and limits

These statements concern the worst input in the class. A subsequence with positive density gives a limsup statement. A liminf conclusion needs a uniform positive lower density. General b and the precise linear-density optimum remain open.

## Subexponential overhead

Suppose a group of size m contributes at most (m+1)<sup>c</sup> for fixed c. Concavity of the logarithm bounds the log of the product over g groups by cg ln(1+k/g). Since x ln(1+1/x) tends to zero as x decreases to zero, this is o(k) whenever g = o(k). A bounded number of exceptional sites changes only a constant factor.

## Argument

After taking local-unitary and convex closures, the logarithm of the postselection overhead is O<sub>b</sub>(g log(1+k/g))=o(k). A singleton group imposes no symmetry. For b=1,2 a positive limsup of g/k gives a strictly larger risk limsup.

## Checks and comparisons

Divide the logarithm of the postselection overhead by k. Compare sublinear group count with a positive limiting fraction and check the role of singleton groups.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Sublinear grouping costs subexponential overhead. An improvement on a positive-density subsequence need only affect the upper limit.
