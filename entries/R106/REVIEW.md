# CC-01-R106 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The specified binary [45,26,7] and quantum [[28,4,7]] examples have syndrome covering radius six. Radius five misses targets.

## Hypotheses and limits

Use the explicit column order in the local construction data. For Pauli syndrome evaluation exchange the X and Z halves in the symplectic pairing. The finite evidence supports these matrices without a global parameter claim.

## Syndrome dimensions

A full-rank binary parity check for a [45,26] code has 19 independent rows and 2<sup>19</sup> syndromes. A full stabilizer check for 28 physical and four logical qubits has 24 independent generators. The syndrome counts to be covered are therefore different. In either case a single target missing at radius five proves the lower bound six.

## Argument

The binary rank is 19. Of 524,288 labels, 26,787 are missing through weight five. The first is 47. The 28-site example has 24 independent commuting checks and 91,939 distinct images through weight three. Their XOR convolution has minimum 20. Through weight five, 3,486,999 labels are missing, beginning with 238.

## Checks and comparisons

The witness_three.json columns are pairs (X syndrome, Z syndrome) in low-bit-first check order. The Y syndrome is their XOR. To reconstruct a check row use the Z syndrome column for its X half and the X syndrome column for its Z half. The 28-qubit zero-syndrome logical witness is X0 Z1 X2 X11 Z13 X25 Y27.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

At weight at most five the omitted counts are 26,787 and 3,486,999. The first missing labels are 47 and 238. Both sets are empty at weight six.

## Counting syndromes

Nonzero positions of the self-convolution count covered syndromes. The value at a position counts ordered decompositions. The table distinguishes empirical proportions from asymptotic estimates.
