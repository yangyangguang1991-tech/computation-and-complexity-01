# CC-01-R122 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

A 27-qubit pure detecting code has dimension 2<sup>20</sup> and error span fraction 75/128 yet permits no strict complex extension. Separately the proposed minimum dimension is (1/2+O(n<sup>-1/3</sup>)) 2<sup>n</sup>/(1+nu n), for nu=1 or 3.

## Hypotheses and limits

Maximality is by inclusion. The model detects a single X or all single Paulis, according to nu. It is distinct from arbitrary single-error correction. The finite witness does not prove the asymptotic constant or give a general efficient encoder.

## Dimension of the error span

The identity and the 81 nonidentity single-site Pauli labels give at most 82 images of a 2<sup>20</sup>-dimensional space. A span fraction 75/128 in dimension 2<sup>27</sup> means span dimension 75·2<sup>20</sup>, leaving 53·2<sup>20</sup> orthogonal dimensions. A vector in this complement satisfies cross conditions only. Its own compression conditions still have to hold for an extension.

## Argument

The finite example leaves only flag-zero directions in the orthogonal complement. Their flag-Z expectation prevents extension. The general lower argument uses opposite eigenvalues and real constraints. The upper construction requires simultaneous frames, commuting checks and the flag argument.

## Checks and comparisons

In the 27-qubit witness, six branch checks generate sixteen translations. The error span has dimension (64+10+1)·2<sup>20</sup>, or 75/128 of the ambient space. The test for maximality concerns arbitrary complex extensions. The general existence argument is separate.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The 27-site example spans 75/128 of the ambient space. The asymptotic argument also uses a simultaneous orthogonality construction.
