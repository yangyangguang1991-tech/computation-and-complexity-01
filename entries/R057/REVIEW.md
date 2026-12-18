# CC-01-R057 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For nonnegative spectra with descents only at powers of two or one below them, sorted computational order is proposed to maximize the one-operator fourth moment. A rank b=2<sup>k</sup>-1 projector satisfies F≤b(b<sup>2</sup>-b+1).

## Hypotheses and limits

The separate seven-vector statement assumes B<sub>01</sub> and B<sub>02</sub> at most two. A projection bound alone does not establish bipartite entropy optimization.

## A fourth-moment normalization

For a computational basis vector on k qubits, exactly 2<sup>k</sup> phase-free Pauli labels have nonzero expectation. Each of these expectations is ±1. The sum of fourth powers divided by d = 2<sup>k</sup> is consequently one. Permuting the basis vector leaves this value unchanged.

## Argument

The Pauli fourth-power sum uses normalization 1/d. At d=4 take the projection complementary to one computational vector. Identity and three diagonal Paulis contribute (3<sup>4</sup>+3)/4=21, attaining the b=3 formula.

## Checks and comparisons

For the rank-three diagonal projector enumerate the four nonzero Pauli traces. Divide their fourth-power sum by the ambient dimension before comparing it with the bound.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The third tensor factor is conjugated so the product phase is preserved. Nonzero XOR leaves one fewer completion than zero XOR.
