# CC-01-R086 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

In one four-state example every finite-round optimum falls short of S but order log(1/ε) rounds approach it to ε. In a second example even the closure stays strictly below S.

## Hypotheses and limits

Han, Theorem 7 on page 8, already exhibits strict separation for an irregular example. Compare the full input, explicit gap and convergence rate separately. No priority is claimed for the separation phenomenon.

## Exponential gaps and message counts

If c b<sup>−m</sup> ≤ S−P<sub>m</sub> ≤ C a<sup>−m</sup> for constants c,C > 0 and b ≥ a > 1, finite m never attains S. Error at most ε requires m ≥ ln(c/ε)/ln b, and m ≥ ln(C/ε)/ln a suffices up to rounding. This yields logarithmic order. A positive gap for the closure would be a different property.

## Argument

For the algebraic-height input the stated bounds on S-P<sub>m</sub> are κ times 200<sup>-m</sup> from below and S times 0.274<sup>m-3</sup> from above. Changing the height to 5797/10000 changes both axes and priors. The two separable optima are different.

## Checks and comparisons

Compare Han, Theorem 7 on page 8. Preserve both the changed priors and changed axes. A difference of the two separable optimum values would not be a lower bound on either local gap.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The 77 rational rows give 528 affine tests before applying the eight symmetries, 4,224 transformed tests and 39,904 strict comparisons across the orbit. The separation margins require the analytic error propagation argument.
