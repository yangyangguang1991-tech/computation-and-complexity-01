# Measurements and circuits

[Volume](../README.md) · [Catalog](../CATALOG.md) · [PDF guide](../Guide.pdf)

### [CC-01-R001 · Worst coordinate variance with noisy readout](../entries/R001/README.md)

On N independent copies, conditional on the setting, readout noise has a known law independent of the state, ideal outcome and history. For positive information value τ the minimax weighted variance under global unbiasedness is 1/(Nτ). At τ=0 global unbiasedness is impossible. Repeating one fixed product distribution costs 3/N in the example, versus 5/(2N) for general designs.

The copies are independent. The basis rule does not know the state. Readout errors within a trial may be correlated. The claim concerns variance under unbiasedness. Simultaneous confidence guarantees require a separate analysis.

[Full paper](../entries/R001/R001.pdf) · [Proof](../entries/R001/R001.pdf#page=2) · [Scope](../entries/R001/REVIEW.md) · [Sources](../entries/R001/REFERENCES.md) · [Reproduction](../entries/R001/REPRODUCE.md) · [Citation](../entries/R001/CITATION.cff)

### [CC-01-R005 · CNOT costs of score-optimal shadow circuits](../entries/R005/README.md)

For three qubits the all-to-all and path minima are 4 and 5. For four they are 6 and 7. The specified two-axis class on a path costs 8.

Free local Cliffords and no ancilla. Input quotienting does not allow free rewiring. All-to-all costs also follow by filtering CliffordOpt. The general path constructions give upper bounds 4n-7 for odd n and 4n-8 for even n in their respective ranges.

[Full paper](../entries/R005/R005.pdf) · [Proof](../entries/R005/R005.pdf#page=3) · [Scope](../entries/R005/REVIEW.md) · [Sources](../entries/R005/REFERENCES.md) · [Reproduction](../entries/R005/REPRODUCE.md) · [Citation](../entries/R005/CITATION.cff)

### [CC-01-R008 · Spreading two Pauli generators on a tree](../entries/R008/README.md)

Local Cliffords are free, wires are fixed, there are no ancillas and other generator images are free. For odd n the tree cost is 2(n-1) and the complete-graph cost is 3(n-1)/2. Even n is impossible.

The symplectic product of global X and Z is n modulo two. On complete hardware new support and new local anticommutation require separate gates. The extension uses the CNOTs a → b, c → a and b → c in that order. Both costs vanish for n=1.

[Full paper](../entries/R008/R008.pdf) · [Proof](../entries/R008/R008.pdf#page=3) · [Scope](../entries/R008/REVIEW.md) · [Sources](../entries/R008/REFERENCES.md) · [Reproduction](../entries/R008/REPRODUCE.md) · [Citation](../entries/R008/CITATION.cff)

### [CC-01-R009 · Local stability of a Clifford shadow optimum](../entries/R009/README.md)

For n=1 the score is constant. For n=3 or n≥5 the extremum is strict modulo local orbits. At n=2 and 4 extra flat axes coexist with non-strict optimality.

At n=2,4 the kernel dimensions are 14,42 and orbit dimensions 10,24. Known global results justify optimality there. Flat individual axes do not establish flatness of arbitrary linear combinations. General global optimality in all dimensions is open here.

[Full paper](../entries/R009/R009.pdf) · [Proof](../entries/R009/R009.pdf#page=2) · [Scope](../entries/R009/REVIEW.md) · [Sources](../entries/R009/REFERENCES.md) · [Reproduction](../entries/R009/REPRODUCE.md) · [Citation](../entries/R009/CITATION.cff)

### [CC-01-R010 · Simultaneous replacement of arbitrary Pauli rotations](../entries/R010/README.md)

Three arbitrary-angle rotations always permit one Clifford probability law for all squared Pauli transfers. Four may fail on two or more qubits. Weights are nonnegative and sum to one.

A single qubit always permits replacement. This is a fixed-angle statement. T counts, angle averages and endpoint minors are separate questions. Drury gives a general obstruction. Priority for a minimal construction is unassigned.

[Full paper](../entries/R010/R010.pdf) · [Proof](../entries/R010/R010.pdf#page=3) · [Scope](../entries/R010/REVIEW.md) · [Sources](../entries/R010/REFERENCES.md) · [Reproduction](../entries/R010/REPRODUCE.md) · [Citation](../entries/R010/CITATION.cff)

### [CC-01-R011 · An exact four-T compiler and a five-T obstruction](../entries/R011/README.md)

On a fixed register one distribution matches all squared Pauli transfer entries through four T gates. Five can fail for n≥2. At n≥4 the worst support size at the positive threshold is 16.

One qubit never fails. The result preserves probabilities of Pauli transitions. It does not express the unitary channel as a mixture, allow initialized or discarded registers, or cover arbitrary rotation angles. The 100-qubit input and exact certificate accompany the compiler.

[Full paper](../entries/R011/R011.pdf) · [Proof](../entries/R011/R011.pdf#page=3) · [Scope](../entries/R011/REVIEW.md) · [Sources](../entries/R011/REFERENCES.md) · [Reproduction](../entries/R011/REPRODUCE.md) · [Citation](../entries/R011/CITATION.cff)

### [CC-01-R076 · Corner derivatives of a black-box quantum measurement](../entries/R076/README.md)

For fixed mixed derivative order J, T≥J copies per call, absolute error ε T<sup>J</sup> and failure probability α, the proposed expected call cost is Θ(ε<sup>-2</sup> ln(1/α) min(T,ln(1/ε))<sup>2J</sup>). Assume 0<α≤1/4 and sufficiently small normalized ε.

A call receives T copies of the selected state. The chosen state may vary between calls. Total copy use multiplies the call cost by T. Independent choices at every position would define another experiment.

[Full paper](../entries/R076/R076.pdf) · [Proof](../entries/R076/R076.pdf#page=2) · [Scope](../entries/R076/REVIEW.md) · [Sources](../entries/R076/REFERENCES.md) · [Reproduction](../entries/R076/REPRODUCE.md) · [Citation](../entries/R076/CITATION.cff)

### [CC-01-R114 · Random Pauli shadows and a three-qubit counterexample](../entries/R114/README.md)

For a universal all-state unbiased matrix report from a separable one-copy measurement, random Pauli sampling minimizes the worst variance over norm-one Hermitian tests. The value equals 3<sup>k</sup> through k=2 and exceeds it for k≥3.

Fix the report before the observable, and choose the observable independently of records. Input separability and measurement separability are different. The counterexample addresses the extension to general observables. Single-Pauli formulas remain intact.

[Full paper](../entries/R114/R114.pdf) · [Proof](../entries/R114/R114.pdf#page=3) · [Scope](../entries/R114/REVIEW.md) · [Sources](../entries/R114/REFERENCES.md) · [Reproduction](../entries/R114/REPRODUCE.md) · [Citation](../entries/R114/CITATION.cff)

### [CC-01-R115 · Variance growth for product and separable inputs](../entries/R115/README.md)

For pure product and fully separable inputs the proposed kth root limit for both variance and second moment is C=a+9/(4a), a=(11-√(13))/4, approximately 3.065741454.

A root limit and even matching order up to constants allow a finite-k value different from C<sup>k</sup>.

[Full paper](../entries/R115/R115.pdf) · [Proof](../entries/R115/R115.pdf#page=2) · [Scope](../entries/R115/REVIEW.md) · [Sources](../entries/R115/REFERENCES.md) · [Reproduction](../entries/R115/REPRODUCE.md) · [Citation](../entries/R115/CITATION.cff)

### [CC-01-R116 · A variational formula at fixed entanglement depth](../entries/R116/README.md)

For fixed b the common variance and second-moment base C<sub>b</sub> is the maximum over block sizes j≤b and pure j-qubit states of Gamma(T<sub>j</sub>)<sup>1/j</sup>. The unrestricted base is the supremum over b.

The report remains unbiased on all states. The finite algebraic characterization carries no efficiency claim. It need not select the largest allowed block, and C∞ is still unknown.

[Full paper](../entries/R116/R116.pdf) · [Proof](../entries/R116/R116.pdf#page=2) · [Scope](../entries/R116/REVIEW.md) · [Sources](../entries/R116/REFERENCES.md) · [Reproduction](../entries/R116/REPRODUCE.md) · [Citation](../entries/R116/CITATION.cff)

### [CC-01-R117 · Strict growth with weak input entanglement](../entries/R117/README.md)

The rational certificates support C₁<C₂<C₄. The first two bases are about 3.065741454089 and 3.065838447446. A four-qubit witness gives C₄>3.065838447450.

The fourth-power comparison certifies a strict inequality for the Γ parameters. Its margin does not give the difference between the four-site variances or determine C₄ exactly. The transfer to the variance exponent is analytical. The strict comparison is C₂<C₃ while C₃<C₄ remains open.

[Full paper](../entries/R117/R117.pdf) · [Proof](../entries/R117/R117.pdf#page=3) · [Scope](../entries/R117/REVIEW.md) · [Sources](../entries/R117/REFERENCES.md) · [Reproduction](../entries/R117/REPRODUCE.md) · [Citation](../entries/R117/CITATION.cff)

### [CC-01-R118 · Uniform bounds under a pair budget](../entries/R118/README.md)

For at most r disjoint pairs per pure component and k-2r remaining sites at full budget, worst variance and second moment have proposed order C₁<sup>k-2r</sup> C₂<sup>2r</sup>/√(1+r).

The denominator depends on the number of pairs. Interpolation between the two endpoint constructions alone would not give the uniform upper bound. The same universal reporting model is used throughout.

[Full paper](../entries/R118/R118.pdf) · [Proof](../entries/R118/R118.pdf#page=3) · [Scope](../entries/R118/REVIEW.md) · [Sources](../entries/R118/REFERENCES.md) · [Reproduction](../entries/R118/REPRODUCE.md) · [Citation](../entries/R118/CITATION.cff)

### [CC-01-R119 · Three-qubit separation and unrestricted bounds](../entries/R119/README.md)

The bounds are C₁<C₂<C₃ and 3.0659938<C∞<3.1897693274. The three-qubit example alone exceeds the certified upper endpoint of C₂.

The six-site witness bounds the unrestricted base from below. Increasing witness values do not imply C₃<C₄ or C₅<C₆, nor do they determine C₆ exactly.

[Full paper](../entries/R119/R119.pdf) · [Proof](../entries/R119/R119.pdf#page=2) · [Scope](../entries/R119/REVIEW.md) · [Sources](../entries/R119/REFERENCES.md) · [Reproduction](../entries/R119/REPRODUCE.md) · [Citation](../entries/R119/CITATION.cff)

### [CC-01-R120 · Independent permutation groups and the variance exponent](../entries/R120/README.md)

Fix b and allow up to b-1 exceptional sites. If the remaining blocks form g=o(k) independently permutation-symmetric groups, the proposed worst-risk base stays C<sub>b</sub> even with intergroup entanglement.

These statements concern the worst input in the class. A subsequence with positive density gives a limsup statement. A liminf conclusion needs a uniform positive lower density. General b and the precise linear-density optimum remain open.

[Full paper](../entries/R120/R120.pdf) · [Proof](../entries/R120/R120.pdf#page=2) · [Scope](../entries/R120/REVIEW.md) · [Sources](../entries/R120/REFERENCES.md) · [Reproduction](../entries/R120/REPRODUCE.md) · [Citation](../entries/R120/CITATION.cff)
