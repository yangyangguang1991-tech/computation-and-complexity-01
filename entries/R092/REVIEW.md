# CC-01-R092 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For q=(1−a)/(1+a), the one-copy error is of order q<sup>m</sup> for fixed a. As kq<sup>m</sup> diverges and kq<sup>2m</sup> tends to zero, the minimax error tends to 1/3 if real outputs may disagree and both simulators may change the ideal label in the local output field. Real agreement or mandatory label fidelity for either simulator gives a limit of 1/2.

## Hypotheses and limits

Real disagreement and simulator label fidelity are separate constraints. The error uses three worst-input total variation comparisons.

## Compatibility of the two limits

Let 0 < q < 1 and take m to be the floor of c ln(k)/ln(1/q) with 1/2 < c < 1. Rounding changes q<sup>m</sup> by a bounded factor. Then kq<sup>m</sup> grows as k<sup>1−c</sup>, whereas kq<sup>2m</sup> decays as k<sup>1−2c</sup>. Thus the stated intermediate regime is nonempty.

## Argument

Use independent copies, honest outputs and worst-input joint total variation under a worst-case message cap. At a=1/3 choose m=floor(3 log₂(k)/4). The two scales have orders k<sup>1/4</sup> and k<sup>-1/2</sup>.

## Checks and comparisons

Substitute the stated message cap into both asymptotic scales. Bound the effect of the floor and compare the joint output laws under the same worst-case input.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The intermediate regime uses both growth conditions on the number of coordinates. Enforcing agreement changes the limiting error.
