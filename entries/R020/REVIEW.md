# CC-01-R020 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The specified amplification of the complement of the seven-cycle uses the minimum number of qubits for its exact Pauli anticommutation graph.

## Hypotheses and limits

The anti-cycle and the amplification are prior constructions. The resource statement concerns their exact graph realization. No general measurement lower bound or priority for the rank identity is asserted.

## Cost of an alternating form

An anticommutation matrix realized on m qubits factors as PᵀJP over the binary field, with J the nonsingular symplectic matrix of size 2m. Its rank is at most 2m. Conversely, symplectic reduction realizes an alternating matrix of rank 2s by s symplectic pairs when repeated labels are permitted. Any requirement that labels be distinct needs its own check.

## Argument

For binary adjacency rank r put t(H)=1 when the all-ones vector is outside the image. Then r(G[H])=abs(V(G)) r(H)+t(H) r(G) and t(G[H])=t(G)t(H). Split off an odd kernel vector if t(H)=1. Otherwise an invertible shear removes the cross term.

## Checks and comparisons

Split the rank calculation according to whether the all-ones vector belongs to the image over the binary field. Apply the kernel test separately to the image condition on the product.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The alternating-rank computation tracks the all-ones vector in the image as well as rank. The representation dimension follows from the lower bound and a realization.
