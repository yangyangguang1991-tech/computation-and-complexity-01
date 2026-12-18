# CC-01-R011 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

On a fixed register one distribution matches all squared Pauli transfer entries through four T gates. Five can fail for n≥2. At n≥4 the worst support size at the positive threshold is 16.

## Hypotheses and limits

One qubit never fails. The result preserves probabilities of Pauli transitions. It does not express the unitary channel as a mixture, allow initialized or discarded registers, or cover arbitrary rotation angles. The 100-qubit input and exact certificate accompany the compiler.

## Arithmetic of the representatives

With eleven dependency types, three binary pairings and two relative signs the product count is 11·2³·2 = 176. For rational coefficients a,b the equality a+b√2 = 0 forces a = b = 0 by irrationality. Coefficientwise comparison is therefore exact. The count alone does not prove that reduction to the representatives preserves every input circuit.

## Argument

Rank three leaves 11 word and dependency types, eight symplectic Gram patterns and two relative signs. Integer pairs propagate amplitudes. After candidate support selection, the finite certificate checks the rational and square-root-of-two coefficients exactly. The compiler transports the small representatives back to the input register.

## Reading the finite certificate

The classification counts 11 ordered dependence patterns, eight alternating Gram matrices and two relative signs. The dependent axis retains a Hermitian sign determined by the ordered Pauli product. The compiler maps the representative back by at most two transvections for each prescribed independent image. Four independent local T gates give sixteen distinct positive outcomes on a single column. For n≥4 this proves sharpness even for mixtures of entangling Cliffords. The one-qubit case admits a mixture without a gate-count restriction. The five-gate obstruction requires at least two qubits.

## Checks and comparisons

The local certificate contains 176 representatives. The compiler test covers 4,284 circuits. The 100-qubit input and reference mixture accompany the compiler. The programs share the pinned local certificate, so agreement alone cannot establish its completeness.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The 176 cases use eleven dependency types, eight Gram types and two signs. The conclusion assumes a fixed register without initialized or discarded ancillas.
