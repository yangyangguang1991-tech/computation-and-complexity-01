# CC-01-R060 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed B≥2 and Haar eigenframes with maximum eigenvalue at most B/r and n<sup>-a</sup>≤ε≤1/64 in full trace norm, the proposed leading terms of log2 settings and log₂(copies times ε<sup>2</sup>) are n g(α) and n(1+α+g(α)).

## Hypotheses and limits

A full-rank flat spectrum is already known. No uniform hardness for every prescribed spectrum follows. The estimates at the high-rank endpoint and in the polynomial-loss windows require separate arguments.

## A spectral consistency condition

A rank-r density matrix has largest eigenvalue at least 1/r by normalization. Thus the condition λ<sub>max</sub> ≤ B/r requires B ≥ 1. It also implies 1/r ≤ Tr(ρ²) ≤ B/r by Cauchy–Schwarz and the bound on the largest eigenvalue. Both inequalities hold for every frame, before any averaging.

## Argument

Success for each admissible spectrum is averaged over frame and readout randomness. A converse may select a difficult spectrum. The fixed product-setting information bound needs log(T+1) polynomial in n. The sample bound must retain its stated measurement class.

## Checks and comparisons

Separate the randomness in the eigenframe from the sampling of the outcomes. In the converse, check which spectrum is fixed and where the growth restriction on T enters.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The lower bound is worst-case over spectra in the specified class. The maximally mixed state alone needs no samples. Information is measured against the posterior mixture.
