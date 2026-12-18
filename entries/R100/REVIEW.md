# CC-01-R100 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For n=2<sup>t</sup>≥32 there are n-1 physical qubits. Let A=2<sup>n-1</sup>/n. A maximal single-X-error correcting subspace containing at least A-n+2 computational basis states can have dimension A or any integer from A-n+2 through A-n/2+2.

## Hypotheses and limits

Containing the specified number of basis states is stronger than a dimension lower bound. Maximality tests all complex extensions. Correction of all single-site Paulis is outside this statement.

## A dimension bound from orthogonal images

For a pure code correcting a single X error on n−1 qubits, the identity and the n−1 single flips give n mutually orthogonal images, all of the same dimension K. Hence nK ≤ 2<sup>n−1</sup>. The purity assumption is essential to this dimension count.

## Argument

The 31-qubit register corresponds to n=32. The containment threshold is A-30. The dimension list consists of A-30 through A-14 together with A, eighteen values in total.

## Checks and comparisons

Translate the register size to the extended binary length. Count the consecutive dimensions inclusively and add the isolated perfect dimension.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The dimension interval requires at least A minus n plus two computational basis vectors. The isolated endpoint is counted once.
