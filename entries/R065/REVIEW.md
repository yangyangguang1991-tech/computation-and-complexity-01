# CC-01-R065 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For all n-qubit states, fixed success probability strictly between one half and one and half trace norm error 0<ε≤ε₀<2/(3 π), the proposed copy complexity is Θ(10<sup>n</sup>/ε<sup>2</sup>). Each copy is measured with effects separable across its qubits. Only the classical history passes between copies.

## Hypotheses and limits

The proposed improvement removes the √n loss in the adaptive lower bound. It needs spectral control, integrability at the cutoff, conditional cancellation of scores and uniform estimates as ε tends to zero. Numerical tests of a finite ensemble do not establish these uniform estimates.

## Summing the Pauli costs

There are C(n,j)3<sup>j</sup> phase-free words of support size j. A uniform product setting matches such a word with probability 3<sup>−j</sup>. Summing the reciprocal probabilities over nonidentity words gives ∑<sub>j≥1</sub> C(n,j)9<sup>j</sup> = 10<sup>n</sup>−1. Any minimax lower bound additionally requires a statistical argument.

## Argument

Uniform Pauli design costs 10<sup>n</sup>-1. The lower argument uses a weighted Gaussian prior, physical truncation, likelihood scores and a covariance bound. The standalone manuscript spells out these steps. The earlier adaptive lower bound already allows feedback and loses a factor √(n).

## Input class and success criterion

The worst-case statement is uniform over all density operators on n qubits. It requires a fixed success probability strictly above one half and half trace-norm error ε in the stated small-error range. Measurements may use classical information from earlier copies. They act one qubit at a time in the single-site model. The known uniform Pauli upper bound and the proposed adaptive lower bound play different roles. A one-layer matching that may change from copy to copy leads to a separate optimization.

## Checks and comparisons

The dedicated paper includes spectral moments, covariance interpolation, the physical cutoff, the common likelihood reference law, conditional score cancellation and the uniform small-error argument. These analytical claims are presented for independent review.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Adaptivity uses the classical history and separable normalized effects on each copy. The sample guarantee is uniform over states at fixed success probability.
