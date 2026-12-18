# CC-01-R071 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Write K<sub>e</sub>=min(D<sup>2</sup>,k q<sup>2</sup>,D q e). With sufficient public randomness the proposed sample order for both tasks is max(ε<sup>-2</sup>, D/(K<sub>e</sub> ε<sup>2</sup>), D/(√(K<sub>e</sub>) ε)). Use independent sender–referee links and 0<ε≤1/1024.

## Hypotheses and limits

Exclude k=q=1. The lower bound must handle distinct compression channels and the prescribed link independence. A multipartite preshared state or feedback would change the model.

## The unassisted specialization

At Schmidt rank e = 1 the proposed capacity is min(D²,kq²,Dq). For q ≤ D the first term is redundant, and for q ≥ D both other terms are at least D². This is exactly min(kQ²,DQ) with Q = min(q,D). Thus the two parameterizations agree at the unassisted endpoint.

## Argument

Each source holds one copy. Independent source-center links may have Schmidt rank at most e. The center can jointly measure the normalized sum of swap terms. The individual noncommuting terms need not be read simultaneously. Sending full states recovers ε<sup>-2</sup>.

## Checks and comparisons

Allow independent links between individual nodes and the center. A single spectral measurement of a sum does not require simultaneous readout of all swap terms. Inspect the lower argument for nonidentical compression maps.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The unbiased affine inversion subtracts the offset from the observation. The assistance model uses independent links with no feedback.
