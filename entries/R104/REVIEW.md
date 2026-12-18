# CC-01-R104 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For t=1,2 and sufficiently large physical length p, the claimed smallest maximal pure dimension is Θ(2<sup>p</sup>/p<sup>2t</sup>) for bit flips and for all Pauli errors.

## Hypotheses and limits

The example has dimension 2<sup>290</sup>. Optimal leading constants for maximal pure codes remain open. If degeneracy and dimension one are allowed, the minimum maximal dimension is one.

## Counting products of errors

Each product of two errors of weight at most t has support of size at most 2t. Conversely, a label of weight at most 2t can be split across two disjoint supports of size at most t. Up to phases this gives ∑<sub>j≤2t</sub> C(p,j)c<sup>j</sup> labels with c = 1 for flips and c = 3 for full Pauli errors. For fixed t this has order p<sup>2t</sup>.

## Argument

Products of two correctable errors have weight at most 2t. Image coverage supplies constructions, while the negative spectrum argument bounds maximal pure codes from below. A 320-qubit example has 30 independent checks and encodes 290 logical qubits.

## Checks and comparisons

For every product of two correctable errors, check the weight bound. Locate which part of the proof uses purity and which part only counts distinct images.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The two archived covering traces support checks of the rank-22 and rank-30 instances. The dimension comparison assumes purity.
