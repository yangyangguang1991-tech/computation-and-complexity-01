# CC-01-R076 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed mixed derivative order J, T≥J copies per call, absolute error ε T<sup>J</sup> and failure probability α, the proposed expected call cost is Θ(ε<sup>-2</sup> ln(1/α) min(T,ln(1/ε))<sup>2J</sup>). Assume 0<α≤1/4 and sufficiently small normalized ε.

## Hypotheses and limits

A call receives T copies of the selected state. The chosen state may vary between calls. Total copy use multiplies the call cost by T. Independent choices at every position would define another experiment.

## The truncation crossover

For fixed T and J, the minimum of T and ln(1/ε) equals T once ε ≤ exp(−T). When T ≥ ln(1/ε) the same factor is logarithmic in inverse error. These reductions use the stated absolute tolerance εT<sup>J</sup>, so they cannot be transferred unchanged to a tolerance independent of T.

## Argument

A binomial score converts a corner derivative to a weighted estimation problem. For fixed T the logarithmic growth saturates at T. The lower-bound comparison needs two diagonal effects with every eigenvalue in the unit interval.

## Checks and comparisons

Check the corner derivative by differentiating the binomial weights. Verify that each diagonal effect in the lower bound has all eigenvalues in the allowed interval.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Fix the multi-index, bound the failure probability by one quarter and keep the tensor budget at least the indicated degree. The oracle receives identical tensor factors.
