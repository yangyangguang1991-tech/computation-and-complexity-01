# CC-01-R028 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Surviving λ-1 row losses requires each ordered axis pair at least λ times. For two internally commuting lists the minimum physical qubit count for a cross-commutation table A is its binary rank.

## Hypotheses and limits

The square test is necessary. General capacity remains open. Repeated labels and zero-qubit identity are allowed. An all-ones table has rank one and constant communication cost zero. Deterministic communication upper bounds are separate.

## Factorization of the cross table

Let U and V be the binary spans of the two commuting lists. The first is isotropic in the 2m-dimensional Pauli label space, hence has dimension at most m. The cross pairing has rank at most dim U. Conversely, factor the table as BC with inner dimension r equal to its rank. X labels from the rows of B and Z labels from the columns of C realize the two lists on r qubits.

## Argument

Adding complements gives an antipodal code of distance at least 2 λ. At 4 λ+1 rows the equality Gram matrix is 4 λ I + J, forcing 8 λ+1 to be a square. For A the alternating block matrix has twice its rank. A binary factorization supplies pure X and Z lists.

## Checks and comparisons

Delete any permitted set of rows and retest every required axis pair. In the equality case, check both the Gram matrix and the arithmetic obstruction obtained from it.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Commutativity is imposed separately within each group. The cross table remains arbitrary. A square determinant condition is necessary for the sign matrix.
