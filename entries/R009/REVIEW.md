# CC-01-R009 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For n=1 the score is constant. For n=3 or n≥5 the extremum is strict modulo local orbits. At n=2 and 4 extra flat axes coexist with non-strict optimality.

## Hypotheses and limits

At n=2,4 the kernel dimensions are 14,42 and orbit dimensions 10,24. Known global results justify optimality there. Flat individual axes do not establish flatness of arbitrary linear combinations. General global optimality in all dimensions is open here.

## Tangent directions

Along any differentiable symmetry orbit the score is constant. At a critical point the second derivative along that orbit equals the Hessian evaluated on its tangent vector, since the acceleration term pairs with the zero gradient. For a semidefinite Hessian this puts the tangent in the kernel. Strictness on a transverse slice requires separate control of all additional zero directions.

## Argument

A one-axis displacement changes the score by sin<sup>2</sup>(2t) D. The Pauli Hessian is diagonal with coefficients 8D. An integer forward-difference check has 1,296 coefficients, 1,251 positive, and 44 saturated zero cells including identity. In the regular range the kernel is the 6n-dimensional orbit tangent.

## Local and global optimization

Pauli coordinates diagonalize the second variation. A zero diagonal coefficient implies flatness along that axis only. It does not remove mixed terms of higher order on its span. The finite global certificates through seven qubits and the all-size local argument address distinct questions. A discrete search over CNOT circuits cannot settle the continuous optimization over arbitrary unitaries.

## Checks and comparisons

Differentiate the single-axis expression twice at zero. Check the mixed second derivatives as well, since curvature on coordinate axes alone cannot determine the full Hessian.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The finite coefficient check has 1,251 positive entries and 45 zeros. Separate flat directions at two and four sites do not imply a flat linear span.
