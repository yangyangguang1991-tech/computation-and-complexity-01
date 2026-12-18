# CC-01-R124 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For rank r≥3 put b<sub>r</sub>=ceil((2<sup>r</sup>-1)/3). A pure stabilizer code detecting every single-site Pauli and maximal against arbitrary complex extensions is proposed to exist exactly at n=b<sub>r</sub> or n≥b<sub>r</sub>+2.

## Hypotheses and limits

The ranks-three and four computations are finite tests. This is a distance-two detection problem. Along b<sub>r</sub> and b<sub>r</sub>+1 the ratio to the unrestricted minimum has lower and upper limits two and four respectively, using the asymptotic value of the unrestricted minimum.

## A syndrome count

Each site contributes at most three nonzero binary syndromes, one for each nonidentity Pauli. To cover all 2<sup>r</sup>−1 nonzero syndromes therefore requires n ≥ ceil((2<sup>r</sup>−1)/3). For r = 3 and r = 4 these lower bounds are three and five. The additional alternating-form constraint is needed for the exceptional length.

## Argument

Syndrome lines cover every nonzero label and their alternating forms sum to zero. At rank three the multiset counts for lengths two, three, four and five are 0,7,0,49. Adding two or three lines supplies all larger increments.

## Checks and comparisons

The test enumerates repeated lines as multisets. The spectrum itself uses the form-sum obstruction and a construction by rank recursion, followed by increments two and three.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

After pair cancellation the residual rank bound excludes the three- and five-column cases. The spectrum requires rank at least three and one stabilizer eigenspace.
