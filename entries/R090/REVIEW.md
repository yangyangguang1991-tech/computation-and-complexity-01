# CC-01-R090 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fix the first speaker and message count m before taking k to infinity. With the observer seeing both inputs and every message, the optimized interior Chernoff coefficients multiply.

## Hypotheses and limits

For zero messages and 0<a≤√3/2 the optimum is the limit as α tends to one from below. For √3/2<a<1 it is attained in the interior. The polynomial factor for m≥2 remains undetermined.

## Multiplication before optimization

For fixed distributions P,Q on a finite alphabet and 0 < s < 1, the sum of P<sup>s</sup> Q<sup>1−s</sup> for independent products factors into the product of the component sums by distributivity. The parameter s is common to every component. Optimizing a joint interactive strategy requires a further argument beyond this factorization.

## Argument

The common mass lies between a positive constant times k<sup>-1/2</sup> C<sub>m</sub><sup>k</sup> and C<sub>m</sub><sup>k</sup>. Taking the logarithm per copy removes the term ln(k)/(2k) and identifies the exponent.

## Checks and comparisons

Take the negative logarithm of the two bounds and divide by the number of copies. Confirm that the polynomial prefactor makes no contribution to the limiting rate.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The interior limit first fixes the message count. Endpoint orders require separate limits. The polynomial prefactor for multiple messages remains open.
