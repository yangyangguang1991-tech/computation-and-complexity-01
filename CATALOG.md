# Computation and Complexity, Volume I · Catalog

[Volume](README.md) · [PDF guide](Guide.pdf) · [Offline search](index.html) · [Verification](CHECKS.md)

## Classical graph algorithms

### [CC-01-R000 · Distinguishing arc colorings of complete symmetric digraphs](entries/R000/README.md)

Conjecture 11 fails at eight vertices under its unrestricted reading. Under the special orders of Proposition 10 the stated equality holds.

The forbidden path uses three distinct vertices. The distinguishing counts at orders 1 through 4 are 0, 2, 3, 4. At order 8 the answer is 5 while c(4)+1 = 4. At order C(2l+1,l)+1 for l at least 2 the ordinary index at half order is 2l, so both sides are 2l+1.

[Full paper](entries/R000/R000.pdf) · [Proof](entries/R000/R000.pdf#page=2) · [Scope](entries/R000/REVIEW.md) · [Sources](entries/R000/REFERENCES.md) · [Reproduction](entries/R000/REPRODUCE.md) · [Citation](entries/R000/CITATION.cff)

### [CC-01-R002 · Static greedy sampling on cographs and a four-vertex path](entries/R002/README.md)

Fairfax-Ball already gives uniform sampling on cographs by positive exponential rates. We consider activities, equal rates, substitution of modules and arbitrary positive laws on P4.

On cographs the target has product activity weights. A general output law must factor across union nodes. The full open simplex claim is specific to P4. The fixed public commit establishes the uniform case.

[Full paper](entries/R002/R002.pdf) · [Proof](entries/R002/R002.pdf#page=3) · [Scope](entries/R002/REVIEW.md) · [Sources](entries/R002/REFERENCES.md) · [Reproduction](entries/R002/REPRODUCE.md) · [Citation](entries/R002/CITATION.cff)

### [CC-01-R004 · The five-vertex path revisited](entries/R004/README.md)

We reproduce Fairfax-Ball’s result for the five-vertex path. Uniform output is in the closure, and no finite strictly positive rate vector attains it. The classification through order four is also prior work.

The positive-rate family and the exact variation distance appear in Fairfax-Ball’s proof. An induced five-vertex path alone need not obstruct uniformity on a larger graph.

[Full paper](entries/R004/R004.pdf) · [Proof](entries/R004/R004.pdf#page=2) · [Scope](entries/R004/REVIEW.md) · [Sources](entries/R004/REFERENCES.md) · [Reproduction](entries/R004/REPRODUCE.md) · [Citation](entries/R004/CITATION.cff)

### [CC-01-R006 · Greedy laws on cycles, paths and trees with attached leaves](entries/R006/README.md)

Uniformity fails even in the closure of the output laws on every cycle of length 3k with integer k ≥ 2. We also treat paths, trees of radius at most two and positive activities on trees with a private leaf at every vertex.

Credit Fairfax-Ball for that C6 bound, the P6 bound and star coronas including the corona of P3. The larger families, strict association and seven-vertex witness require separate comparison. Closure takes limits of fixed rate vectors. Mixing laws changes the model. A classification for all trees remains open.

[Full paper](entries/R006/R006.pdf) · [Proof](entries/R006/R006.pdf#page=3) · [Scope](entries/R006/REVIEW.md) · [Sources](entries/R006/REFERENCES.md) · [Reproduction](entries/R006/REPRODUCE.md) · [Citation](entries/R006/CITATION.cff)

### [CC-01-R017 · Lift ranks and extended formulations for stretched cliques](entries/R017/README.md)

Starting from FRAC, for d≥0 and s,t≥1 both linear ranks are d+s+t-2. The proposed semidefinite rank is d when s=t=1 and d+1 otherwise. The formulation has linear size.

The relevant results are in arXiv:2501.07413v3, Lemma 13, Proposition 20 and Theorem 21. The local sign correction does not by itself justify the induction for the lower bound. The finite test does not disprove the cited theorem.

[Full paper](entries/R017/R017.pdf) · [Proof](entries/R017/R017.pdf#page=3) · [Scope](entries/R017/REVIEW.md) · [Sources](entries/R017/REFERENCES.md) · [Reproduction](entries/R017/REPRODUCE.md) · [Citation](entries/R017/CITATION.cff)

### [CC-01-R025 · Uniform families with a prescribed number of disjoint pairs](entries/R025/README.md)

Each member of a d-uniform family has at most one disjoint partner. For n≥2d put N=C(2d-1,d) and h=n-2d. If N-m has binomial expansion sum C(a<sub>j</sub>,j), the proposed maximum with m pairs is 2m + sum C(h+a<sub>j</sub>,a<sub>j</sub>-j).

For n<2d only m=0 is possible. The size and an extremal construction do not classify every equality family for intermediate m. The upper bound depends on the exterior-algebra argument. The construction alone gives only the lower bound.

[Full paper](entries/R025/R025.pdf) · [Proof](entries/R025/R025.pdf#page=3) · [Scope](entries/R025/REVIEW.md) · [Sources](entries/R025/REFERENCES.md) · [Reproduction](entries/R025/REPRODUCE.md) · [Citation](entries/R025/CITATION.cff)

## Measurements and circuits

### [CC-01-R001 · Worst coordinate variance with noisy readout](entries/R001/README.md)

On N independent copies, conditional on the setting, readout noise has a known law independent of the state, ideal outcome and history. For positive information value τ the minimax weighted variance under global unbiasedness is 1/(Nτ). At τ=0 global unbiasedness is impossible. Repeating one fixed product distribution costs 3/N in the example, versus 5/(2N) for general designs.

The copies are independent. The basis rule does not know the state. Readout errors within a trial may be correlated. The claim concerns variance under unbiasedness. Simultaneous confidence guarantees require a separate analysis.

[Full paper](entries/R001/R001.pdf) · [Proof](entries/R001/R001.pdf#page=2) · [Scope](entries/R001/REVIEW.md) · [Sources](entries/R001/REFERENCES.md) · [Reproduction](entries/R001/REPRODUCE.md) · [Citation](entries/R001/CITATION.cff)

### [CC-01-R005 · CNOT costs of score-optimal shadow circuits](entries/R005/README.md)

For three qubits the all-to-all and path minima are 4 and 5. For four they are 6 and 7. The specified two-axis class on a path costs 8.

Free local Cliffords and no ancilla. Input quotienting does not allow free rewiring. All-to-all costs also follow by filtering CliffordOpt. The general path constructions give upper bounds 4n-7 for odd n and 4n-8 for even n in their respective ranges.

[Full paper](entries/R005/R005.pdf) · [Proof](entries/R005/R005.pdf#page=3) · [Scope](entries/R005/REVIEW.md) · [Sources](entries/R005/REFERENCES.md) · [Reproduction](entries/R005/REPRODUCE.md) · [Citation](entries/R005/CITATION.cff)

### [CC-01-R008 · Spreading two Pauli generators on a tree](entries/R008/README.md)

Local Cliffords are free, wires are fixed, there are no ancillas and other generator images are free. For odd n the tree cost is 2(n-1) and the complete-graph cost is 3(n-1)/2. Even n is impossible.

The symplectic product of global X and Z is n modulo two. On complete hardware new support and new local anticommutation require separate gates. The extension uses the CNOTs a → b, c → a and b → c in that order. Both costs vanish for n=1.

[Full paper](entries/R008/R008.pdf) · [Proof](entries/R008/R008.pdf#page=3) · [Scope](entries/R008/REVIEW.md) · [Sources](entries/R008/REFERENCES.md) · [Reproduction](entries/R008/REPRODUCE.md) · [Citation](entries/R008/CITATION.cff)

### [CC-01-R009 · Local stability of a Clifford shadow optimum](entries/R009/README.md)

For n=1 the score is constant. For n=3 or n≥5 the extremum is strict modulo local orbits. At n=2 and 4 extra flat axes coexist with non-strict optimality.

At n=2,4 the kernel dimensions are 14,42 and orbit dimensions 10,24. Known global results justify optimality there. Flat individual axes do not establish flatness of arbitrary linear combinations. General global optimality in all dimensions is open here.

[Full paper](entries/R009/R009.pdf) · [Proof](entries/R009/R009.pdf#page=2) · [Scope](entries/R009/REVIEW.md) · [Sources](entries/R009/REFERENCES.md) · [Reproduction](entries/R009/REPRODUCE.md) · [Citation](entries/R009/CITATION.cff)

### [CC-01-R010 · Simultaneous replacement of arbitrary Pauli rotations](entries/R010/README.md)

Three arbitrary-angle rotations always permit one Clifford probability law for all squared Pauli transfers. Four may fail on two or more qubits. Weights are nonnegative and sum to one.

A single qubit always permits replacement. This is a fixed-angle statement. T counts, angle averages and endpoint minors are separate questions. Drury gives a general obstruction. Priority for a minimal construction is unassigned.

[Full paper](entries/R010/R010.pdf) · [Proof](entries/R010/R010.pdf#page=3) · [Scope](entries/R010/REVIEW.md) · [Sources](entries/R010/REFERENCES.md) · [Reproduction](entries/R010/REPRODUCE.md) · [Citation](entries/R010/CITATION.cff)

### [CC-01-R011 · An exact four-T compiler and a five-T obstruction](entries/R011/README.md)

On a fixed register one distribution matches all squared Pauli transfer entries through four T gates. Five can fail for n≥2. At n≥4 the worst support size at the positive threshold is 16.

One qubit never fails. The result preserves probabilities of Pauli transitions. It does not express the unitary channel as a mixture, allow initialized or discarded registers, or cover arbitrary rotation angles. The 100-qubit input and exact certificate accompany the compiler.

[Full paper](entries/R011/R011.pdf) · [Proof](entries/R011/R011.pdf#page=3) · [Scope](entries/R011/REVIEW.md) · [Sources](entries/R011/REFERENCES.md) · [Reproduction](entries/R011/REPRODUCE.md) · [Citation](entries/R011/CITATION.cff)

### [CC-01-R076 · Corner derivatives of a black-box quantum measurement](entries/R076/README.md)

For fixed mixed derivative order J, T≥J copies per call, absolute error ε T<sup>J</sup> and failure probability α, the proposed expected call cost is Θ(ε<sup>-2</sup> ln(1/α) min(T,ln(1/ε))<sup>2J</sup>). Assume 0<α≤1/4 and sufficiently small normalized ε.

A call receives T copies of the selected state. The chosen state may vary between calls. Total copy use multiplies the call cost by T. Independent choices at every position would define another experiment.

[Full paper](entries/R076/R076.pdf) · [Proof](entries/R076/R076.pdf#page=2) · [Scope](entries/R076/REVIEW.md) · [Sources](entries/R076/REFERENCES.md) · [Reproduction](entries/R076/REPRODUCE.md) · [Citation](entries/R076/CITATION.cff)

### [CC-01-R114 · Random Pauli shadows and a three-qubit counterexample](entries/R114/README.md)

For a universal all-state unbiased matrix report from a separable one-copy measurement, random Pauli sampling minimizes the worst variance over norm-one Hermitian tests. The value equals 3<sup>k</sup> through k=2 and exceeds it for k≥3.

Fix the report before the observable, and choose the observable independently of records. Input separability and measurement separability are different. The counterexample addresses the extension to general observables. Single-Pauli formulas remain intact.

[Full paper](entries/R114/R114.pdf) · [Proof](entries/R114/R114.pdf#page=3) · [Scope](entries/R114/REVIEW.md) · [Sources](entries/R114/REFERENCES.md) · [Reproduction](entries/R114/REPRODUCE.md) · [Citation](entries/R114/CITATION.cff)

### [CC-01-R115 · Variance growth for product and separable inputs](entries/R115/README.md)

For pure product and fully separable inputs the proposed kth root limit for both variance and second moment is C=a+9/(4a), a=(11-√(13))/4, approximately 3.065741454.

A root limit and even matching order up to constants allow a finite-k value different from C<sup>k</sup>.

[Full paper](entries/R115/R115.pdf) · [Proof](entries/R115/R115.pdf#page=2) · [Scope](entries/R115/REVIEW.md) · [Sources](entries/R115/REFERENCES.md) · [Reproduction](entries/R115/REPRODUCE.md) · [Citation](entries/R115/CITATION.cff)

### [CC-01-R116 · A variational formula at fixed entanglement depth](entries/R116/README.md)

For fixed b the common variance and second-moment base C<sub>b</sub> is the maximum over block sizes j≤b and pure j-qubit states of Gamma(T<sub>j</sub>)<sup>1/j</sup>. The unrestricted base is the supremum over b.

The report remains unbiased on all states. The finite algebraic characterization carries no efficiency claim. It need not select the largest allowed block, and C∞ is still unknown.

[Full paper](entries/R116/R116.pdf) · [Proof](entries/R116/R116.pdf#page=2) · [Scope](entries/R116/REVIEW.md) · [Sources](entries/R116/REFERENCES.md) · [Reproduction](entries/R116/REPRODUCE.md) · [Citation](entries/R116/CITATION.cff)

### [CC-01-R117 · Strict growth with weak input entanglement](entries/R117/README.md)

The rational certificates support C₁<C₂<C₄. The first two bases are about 3.065741454089 and 3.065838447446. A four-qubit witness gives C₄>3.065838447450.

The fourth-power comparison certifies a strict inequality for the Γ parameters. Its margin does not give the difference between the four-site variances or determine C₄ exactly. The transfer to the variance exponent is analytical. The strict comparison is C₂<C₃ while C₃<C₄ remains open.

[Full paper](entries/R117/R117.pdf) · [Proof](entries/R117/R117.pdf#page=3) · [Scope](entries/R117/REVIEW.md) · [Sources](entries/R117/REFERENCES.md) · [Reproduction](entries/R117/REPRODUCE.md) · [Citation](entries/R117/CITATION.cff)

### [CC-01-R118 · Uniform bounds under a pair budget](entries/R118/README.md)

For at most r disjoint pairs per pure component and k-2r remaining sites at full budget, worst variance and second moment have proposed order C₁<sup>k-2r</sup> C₂<sup>2r</sup>/√(1+r).

The denominator depends on the number of pairs. Interpolation between the two endpoint constructions alone would not give the uniform upper bound. The same universal reporting model is used throughout.

[Full paper](entries/R118/R118.pdf) · [Proof](entries/R118/R118.pdf#page=3) · [Scope](entries/R118/REVIEW.md) · [Sources](entries/R118/REFERENCES.md) · [Reproduction](entries/R118/REPRODUCE.md) · [Citation](entries/R118/CITATION.cff)

### [CC-01-R119 · Three-qubit separation and unrestricted bounds](entries/R119/README.md)

The bounds are C₁<C₂<C₃ and 3.0659938<C∞<3.1897693274. The three-qubit example alone exceeds the certified upper endpoint of C₂.

The six-site witness bounds the unrestricted base from below. Increasing witness values do not imply C₃<C₄ or C₅<C₆, nor do they determine C₆ exactly.

[Full paper](entries/R119/R119.pdf) · [Proof](entries/R119/R119.pdf#page=2) · [Scope](entries/R119/REVIEW.md) · [Sources](entries/R119/REFERENCES.md) · [Reproduction](entries/R119/REPRODUCE.md) · [Citation](entries/R119/CITATION.cff)

### [CC-01-R120 · Independent permutation groups and the variance exponent](entries/R120/README.md)

Fix b and allow up to b-1 exceptional sites. If the remaining blocks form g=o(k) independently permutation-symmetric groups, the proposed worst-risk base stays C<sub>b</sub> even with intergroup entanglement.

These statements concern the worst input in the class. A subsequence with positive density gives a limsup statement. A liminf conclusion needs a uniform positive lower density. General b and the precise linear-density optimum remain open.

[Full paper](entries/R120/R120.pdf) · [Proof](entries/R120/R120.pdf#page=2) · [Scope](entries/R120/REVIEW.md) · [Sources](entries/R120/REFERENCES.md) · [Reproduction](entries/R120/REPRODUCE.md) · [Citation](entries/R120/CITATION.cff)

## Channel discrimination

### [CC-01-R003 · One noisy ancillary qubit in channel discrimination](entries/R003/README.md)

The gain is the supremum over distinct unital qubit channel pairs of the ratio of assisted to unassisted one-shot bias at equal priors. For depolarizing visibility v it is max(1,3v/2).

For (1,1/2,1/2) a partially entangled input achieves Q<sup>2</sup> = 16/15 while the Bell branch is 1. Hall's Werner calculation is separate prior work. Individual pairs may have smaller gains.

[Full paper](entries/R003/R003.pdf) · [Proof](entries/R003/R003.pdf#page=3) · [Scope](entries/R003/REVIEW.md) · [Sources](entries/R003/REFERENCES.md) · [Reproduction](entries/R003/REPRODUCE.md) · [Citation](entries/R003/CITATION.cff)

### [CC-01-R007 · When amplitude damping improves discrimination](entries/R007/README.md)

With survival q and axial displacement t, 0 ≤ q ≤ 1 and abs(t) ≤ 1-q. Some pair of unital channels benefits at zero temperature exactly for q>2/5.

At q=2/5 there is no gain. At q=1/2 a nonzero displacement is required. At q=0.51 and t=0 the rank-two square is 2601/2600 and the Bell value is below one. A principal axis suffices for the joint optimum. A fixed entanglement constraint changes that optimization.

[Full paper](entries/R007/R007.pdf) · [Proof](entries/R007/R007.pdf#page=3) · [Scope](entries/R007/REVIEW.md) · [Sources](entries/R007/REFERENCES.md) · [Reproduction](entries/R007/REPRODUCE.md) · [Citation](entries/R007/CITATION.cff)

## Pauli graphs and coloring

### [CC-01-R012 · A failed strict inclusion of graph counting exponents](entries/R012/README.md)

Using base-two logarithms divided by C(n,2), perfect and h-perfect labelled graphs both have exponent 1/2. This addresses one strict step of equation (16) in Xu et al., version 1.

Identical exponents imply neither identical classes nor a counting ratio tending to one. Classical h-perfection and the quantum property are different. The six-vertex certificate includes the partitions.

[Full paper](entries/R012/R012.pdf) · [Proof](entries/R012/R012.pdf#page=2) · [Scope](entries/R012/REVIEW.md) · [Sources](entries/R012/REFERENCES.md) · [Reproduction](entries/R012/REPRODUCE.md) · [Citation](entries/R012/CITATION.cff)

### [CC-01-R013 · The quantum graph speed and three colors](entries/R013/README.md)

The normalized exponent for quantum h-bar-perfect graphs is either 1/2 or 2/3. The latter is equivalent to including every three-colorable graph, equivalently every member F<sub>N</sub> of the three-basis family for all N.

The quantifier over N is essential. Three bases do not amount to three finite examples. Floating searches at N=5 and 6 settle neither closure nor the exponent.

[Full paper](entries/R013/R013.pdf) · [Proof](entries/R013/R013.pdf#page=3) · [Scope](entries/R013/REVIEW.md) · [Sources](entries/R013/REFERENCES.md) · [Reproduction](entries/R013/REPRODUCE.md) · [Citation](entries/R013/CITATION.cff)

### [CC-01-R014 · Odd subdivisions and a sharp weighted increment](entries/R014/README.md)

Replacing an edge by a path of three edges adds one to the unweighted independence number and at most one to the quantum bound. Iteration gives odd path lengths.

The nine-vertex witness gives a lower bound on the quantum value. Minimality and an exhaustive continuous weight diagram remain unproved. Unweighted equality need not propagate to every weighting.

[Full paper](entries/R014/R014.pdf) · [Proof](entries/R014/R014.pdf#page=2) · [Scope](entries/R014/REVIEW.md) · [Sources](entries/R014/REFERENCES.md) · [Reproduction](entries/R014/REPRODUCE.md) · [Citation](entries/R014/CITATION.cff)

### [CC-01-R015 · Weighted Pauli bounds on subdivisions of K4](entries/R015/README.md)

For all positive integral edge lengths and nonnegative vertex weights the squared-expectation bound equals the weighted independence number. With length three on every edge the uniform marginal is 7/16.

Use the complete classical facet description. Omit a family when there is no admissible S or odd cycle. The marginal has a closed form while general branch probabilities use a feasibility program. Joint Clifford operations within a copy are allowed. No optimal finite sample count is claimed.

[Full paper](entries/R015/R015.pdf) · [Proof](entries/R015/R015.pdf#page=3) · [Scope](entries/R015/REVIEW.md) · [Sources](entries/R015/REFERENCES.md) · [Reproduction](entries/R015/REPRODUCE.md) · [Citation](entries/R015/CITATION.cff)

### [CC-01-R016 · Stretching vertices and integer certificates for ordered words](entries/R016/README.md)

For center cost a, original weight t, wing weights b<sub>i</sub> and sum S, the sharp increment is max(a,S-min(t,b<sub>1</sub>,...,b<sub>d</sub>)). Ordered stretches with core positions and clique expansions have weighted equality.

Arbitrary words refer to this ordered construction. Integral certificates assume integral input. Negative target coordinates require additional nonnegativity rows. General graph stretching is outside the equality claim.

[Full paper](entries/R016/R016.pdf) · [Proof](entries/R016/R016.pdf#page=3) · [Scope](entries/R016/REVIEW.md) · [Sources](entries/R016/REFERENCES.md) · [Reproduction](entries/R016/REPRODUCE.md) · [Citation](entries/R016/CITATION.cff)

### [CC-01-R018 · Finite powers recovering the weighted independence number](entries/R018/README.md)

For each finite nonempty graph a single even exponent suffices simultaneously for all nonnegative weights. Four suffices for four-colorable graphs.

The sufficient real bound, an even integer choice and the minimum quantum exponent are different. Tightness of the edge relaxation need not imply quantum tightness. A second Hamiltonian approximation error remains.

[Full paper](entries/R018/R018.pdf) · [Proof](entries/R018/R018.pdf#page=3) · [Scope](entries/R018/REVIEW.md) · [Sources](entries/R018/REFERENCES.md) · [Reproduction](entries/R018/REPRODUCE.md) · [Citation](entries/R018/CITATION.cff)

### [CC-01-R019 · Fractional coloring for powers of a four-qubit state](entries/R019/README.md)

For tensor powers of the encoded plus state at absolute expectation threshold t, the supremum over copy counts is the maximum of (36/7)<sup>h</sup> 9<sup>l</sup> over nonnegative integers with (√(2)/3)<sup>h</sup> (1/3)<sup>l</sup> ≥ t. The exponent is log(36/7)/log(3/√(2)).

The encoded Hoggar cases and the stated entangled stabilizer inputs share an exponent. This does not identify every threshold curve or handle arbitrary entangled logical inputs across blocks.

[Full paper](entries/R019/R019.pdf) · [Proof](entries/R019/R019.pdf#page=3) · [Scope](entries/R019/REVIEW.md) · [Sources](entries/R019/REFERENCES.md) · [Reproduction](entries/R019/REPRODUCE.md) · [Citation](entries/R019/CITATION.cff)

### [CC-01-R020 · Qubit cost of lexicographic amplification](entries/R020/README.md)

The specified amplification of the complement of the seven-cycle uses the minimum number of qubits for its exact Pauli anticommutation graph.

The anti-cycle and the amplification are prior constructions. The resource statement concerns their exact graph realization. No general measurement lower bound or priority for the rank identity is asserted.

[Full paper](entries/R020/R020.pdf) · [Proof](entries/R020/R020.pdf#page=2) · [Scope](entries/R020/REVIEW.md) · [Sources](entries/R020/REFERENCES.md) · [Reproduction](entries/R020/REPRODUCE.md) · [Citation](entries/R020/CITATION.cff)

### [CC-01-R021 · A tensor-power criterion for each fixed state](entries/R021/README.md)

For a fixed finite state ρ and k > 0, a bound C t<sup>−k</sup> on the fractional chromatic number at every positive threshold t and every tensor power is equivalent to membership of the one-copy vector of powered absolute Pauli expectations in STAB. If the bound holds, one may take C = 1.

At a fixed positive threshold the type reduction and error constants are finite. Algebraic degrees can be unbounded across examples. There is no efficiency guarantee or claim of unbounded degree for a single fixed rational input.

[Full paper](entries/R021/R021.pdf) · [Proof](entries/R021/R021.pdf#page=3) · [Scope](entries/R021/REVIEW.md) · [Sources](entries/R021/REFERENCES.md) · [Reproduction](entries/R021/REPRODUCE.md) · [Citation](entries/R021/CITATION.cff)

### [CC-01-R022 · An integer supremum missed at every finite copy count](entries/R022/README.md)

For amplitudes (12,5)/13 and threshold 120 times 119 divided by 169<sup>2</sup>, set m=floor(L/2). The fractional chromatic number is 4(2m+1)/(2m+2), strictly below four for every finite L.

Four is the supremum. This is fractional coloring. Ordinary and distinguishing colorings have different optimization problems.

[Full paper](entries/R022/R022.pdf) · [Proof](entries/R022/R022.pdf#page=2) · [Scope](entries/R022/REVIEW.md) · [Sources](entries/R022/REFERENCES.md) · [Reproduction](entries/R022/REPRODUCE.md) · [Citation](entries/R022/CITATION.cff)

## Readout and schedules

### [CC-01-R023 · Two-axis capacity and concentration of Bell pairs](entries/R023/README.md)

Family A requests X and Z on each site and XX, XZ and ZX on each pair. Family S adds all ZZ requests. For at least three sites this costs exactly one additional setting in the hardware model.

The exchange preserves site count, row count and feasibility on the hardware. It can change individual rows. The unrestricted common-eigenbasis version uses the middle binomial coefficients of k and k-1.

[Full paper](entries/R023/R023.pdf) · [Proof](entries/R023/R023.pdf#page=3) · [Scope](entries/R023/REVIEW.md) · [Sources](entries/R023/REFERENCES.md) · [Reproduction](entries/R023/REPRODUCE.md) · [Citation](entries/R023/CITATION.cff)

### [CC-01-R024 · When an extra matching slot helps](entries/R024/README.md)

The relevant quantity is the running maximum of b minus the lower-shadow size of the first b sets in colex order. Only a new record increases capacity.

The increment refers to maximum matching size. Adding an arbitrary hardware edge may leave it unchanged. The limiting distribution is normalized by the available matching budget.

[Full paper](entries/R024/R024.pdf) · [Proof](entries/R024/R024.pdf#page=2) · [Scope](entries/R024/REVIEW.md) · [Sources](entries/R024/REFERENCES.md) · [Reproduction](entries/R024/REPRODUCE.md) · [Citation](entries/R024/CITATION.cff)

### [CC-01-R026 · Three-axis readout with Bell measurements](entries/R026/README.md)

A graph with 45 vertices and 189 edges takes nine direct settings while its coloring template takes eleven. The decision problem is linear-time through eight settings and NP-complete at nine even on complete hardware.

The graph is an explicit witness. No smallest order is claimed here. For budgets at least ten the hardness statement allows the hardware to be part of the input. Settings and sampled copies are different resources.

[Full paper](entries/R026/R026.pdf) · [Proof](entries/R026/R026.pdf#page=3) · [Scope](entries/R026/REVIEW.md) · [Sources](entries/R026/REFERENCES.md) · [Reproduction](entries/R026/REPRODUCE.md) · [Citation](entries/R026/CITATION.cff)

### [CC-01-R029 · Smallest order beating a coloring template](entries/R029/README.md)

For local product Pauli settings the first possible strict advantage is at eleven vertices. The supplied 26-edge example uses ten rows against eleven.

Minimality refers to vertex count only. Neither the edge count nor uniqueness follows. The supplied graph catalogue and fixed-edge computations are finite evidence. The generators and their input data are included. Exhaustiveness also relies on the stated reduction to critical graphs.

[Full paper](entries/R029/R029.pdf) · [Proof](entries/R029/R029.pdf#page=3) · [Scope](entries/R029/REVIEW.md) · [Sources](entries/R029/REFERENCES.md) · [Reproduction](entries/R029/REPRODUCE.md) · [Citation](entries/R029/CITATION.cff)

### [CC-01-R030 · Settings on powers of cycles](entries/R030/README.md)

We give the setting numbers for third, fourth and fifth neighbors. For fourth neighbors and n≥10 the answer is eleven if 5 divides n and twelve otherwise.

Small complete cycles need separate treatment. Reusing a common orbit table does not give independent searches. The separate row-hitting reconstruction is included. The higher-neighbor statements are partial.

[Full paper](entries/R030/R030.pdf) · [Proof](entries/R030/R030.pdf#page=3) · [Scope](entries/R030/REVIEW.md) · [Sources](entries/R030/REFERENCES.md) · [Reproduction](entries/R030/REPRODUCE.md) · [Citation](entries/R030/CITATION.cff)

### [CC-01-R031 · Balanced stabilizer-basis coverings](entries/R031/README.md)

If every commuting subgroup of rank n-1 occurs equally often, the proposed least positive multiplicities for n=2,3,4 and n≥5 are 1,2,2,3. There are 378 labelled optimal schedules on three qubits.

The known exclusion at multiplicity one and the additional obstruction at two use different arguments. Quotienting by an isotropic subspace reduces higher dimensions. The objective counts multiplicity, with repeated bases allowed.

[Full paper](entries/R031/R031.pdf) · [Proof](entries/R031/R031.pdf#page=3) · [Scope](entries/R031/REVIEW.md) · [Sources](entries/R031/REFERENCES.md) · [Reproduction](entries/R031/REPRODUCE.md) · [Citation](entries/R031/CITATION.cff)

### [CC-01-R032 · Sharp endpoints for random coverage](entries/R032/README.md)

Take m distinct r-site supports with independent uniform q-ary settings across sites and trials. For fixed q,r and m tending to infinity, the endpoint constants multiplying ln m are q<sup>r-1</sup>/(-ln(1-1/q)) and 1/(-ln(1-q<sup>-r</sup>)).

The interpolation result assumes the indicated biregular families. All logarithms here are natural. The output counts settings for coverage and carries no estimation accuracy guarantee.

[Full paper](entries/R032/R032.pdf) · [Proof](entries/R032/R032.pdf#page=3) · [Scope](entries/R032/REVIEW.md) · [Sources](entries/R032/REFERENCES.md) · [Reproduction](entries/R032/REPRODUCE.md) · [Citation](entries/R032/CITATION.cff)

### [CC-01-R033 · First-order thresholds on explicit interaction graphs](entries/R033/README.md)

With fixed alphabet, locality and a uniform probability floor η, combine duplicate support-word requests at their largest quota. An explicit support list determines a first-order completion threshold.

Complexity depends on the explicit lists and the trial horizon, so binary quota encoding matters. For two disjoint binary requests after one row the LP can give 1 while failure is 15/16. First-order relative accuracy cannot certify a finite confidence level.

[Full paper](entries/R033/R033.pdf) · [Proof](entries/R033/R033.pdf#page=3) · [Scope](entries/R033/REVIEW.md) · [Sources](entries/R033/REFERENCES.md) · [Reproduction](entries/R033/REPRODUCE.md) · [Citation](entries/R033/CITATION.cff)

### [CC-01-R034 · Completion-time fluctuations with and without a common core](entries/R034/README.md)

Suppose k<sub>min</sub> ≥ c n₀ for a fixed c>0. With independent identically distributed rows, two fixed interior quantiles of the completion time differ by O(√n₀). Here n₀ is the first n at which the expected minimum normalized count reaches one.

For a star with one million edges, independent uniform axes and quota 14, the 5th, 50th and 95th percentiles are 275, 318 and 369 for one specified pattern, and 333, 358 and 398 for all nine. Each threshold is certified at two adjacent integers.

[Full paper](entries/R034/R034.pdf) · [Proof](entries/R034/R034.pdf#page=3) · [Scope](entries/R034/REVIEW.md) · [Sources](entries/R034/REFERENCES.md) · [Reproduction](entries/R034/REPRODUCE.md) · [Citation](entries/R034/CITATION.cff)

### [CC-01-R035 · How much independence preserves coverage](entries/R035/README.md)

With q, maximum support size R and probability floor η fixed, 2R-wise independence per row preserves the universal first-order threshold on diverging scales. In general 2R-1 does not suffice.

Pairwise support matching can require less than the universal order. At bounded scales the statement is uniform tightness. Critical-window probabilities and approximate matching need additional bounds.

[Full paper](entries/R035/R035.pdf) · [Proof](entries/R035/R035.pdf#page=2) · [Scope](entries/R035/REVIEW.md) · [Sources](entries/R035/REFERENCES.md) · [Reproduction](entries/R035/REPRODUCE.md) · [Citation](entries/R035/CITATION.cff)

### [CC-01-R036 · Trajectory matching and a common refresh clock](entries/R036/README.md)

Positive stationary site kernels with a common lower bound admit a trajectory-based threshold under matching of full trajectories on unions of two supports. A shared refresh process separates update counts from physical time.

The special central limit argument assumes independent targets, k/ln m tending to a strictly positive finite limit and a finite second moment. Positive clock variance requires nonconstant durations. Infinite support carries no input-bit polynomial guarantee.

[Full paper](entries/R036/R036.pdf) · [Proof](entries/R036/R036.pdf#page=3) · [Scope](entries/R036/REVIEW.md) · [Sources](entries/R036/REFERENCES.md) · [Reproduction](entries/R036/REPRODUCE.md) · [Citation](entries/R036/CITATION.cff)

### [CC-01-R037 · Foresight on star measurement schedules](entries/R037/README.md)

The offline adjacent-integer concentration claim assumes k≤C ln m, where m is the number of leaves. The online optimal distribution is a convolution of hitting times without this restriction.

Foresight concerns the settings table alone. For k much larger than ln m, only the common first term q<sup>2</sup> k is claimed here. The offline 95 percent figure is at most 93. Its large second-moment certificate has not been independently replayed.

[Full paper](entries/R037/R037.pdf) · [Proof](entries/R037/R037.pdf#page=2) · [Scope](entries/R037/REVIEW.md) · [Sources](entries/R037/REFERENCES.md) · [Reproduction](entries/R037/REPRODUCE.md) · [Citation](entries/R037/CITATION.cff)

### [CC-01-R038 · A shared one-step transition kernel](entries/R038/README.md)

For the common doubly stochastic three-axis kernel the optimum avoidance radius is bracketed by 0.87753559 and 0.87753560. Approximate stay, forward and reverse probabilities are 0.188702, 0.641346 and 0.169952.

The displayed kernel is rounded. The finer isolation claim and uniqueness up to reversal require the local curvature and root certificates. The objective is word avoidance. It differs from fastest mixing.

[Full paper](entries/R038/R038.pdf) · [Proof](entries/R038/R038.pdf#page=3) · [Scope](entries/R038/REVIEW.md) · [Sources](entries/R038/REFERENCES.md) · [Reproduction](entries/R038/REPRODUCE.md) · [Citation](entries/R038/CITATION.cff)

### [CC-01-R039 · Site-dependent kernels, coloring and odd cycles](entries/R039/README.md)

The best single-edge avoidance factor is the cube root of 5/8. A deterministic three-cycle at one endpoint and a fair mixture of two cyclic moves at the other attain it.

The shared-kernel benchmark, the single-edge optimum and the chromatic decay bound are separate comparisons. The interval, transfer and local perturbation arguments apply to the long-run objective.

[Full paper](entries/R039/R039.pdf) · [Proof](entries/R039/R039.pdf#page=2) · [Scope](entries/R039/REVIEW.md) · [Sources](entries/R039/REFERENCES.md) · [Reproduction](entries/R039/REPRODUCE.md) · [Citation](entries/R039/CITATION.cff)

### [CC-01-R040 · Short horizons and two-step memory](entries/R040/README.md)

With one-step memory the four-row minimax single-word miss probability is 193/336. With two-step memory the guaranteed completion times are 0 for no edges, 15 for nonempty bipartite graphs and 30 at chromatic number three. At four or more colors there is no finite uniform guarantee.

Stations are independent, the rules are time homogeneous and initialization is uniform stationary. Multiple closed classes are allowed. Absence of a deterministic deadline permits eventual coverage.

[Full paper](entries/R040/R040.pdf) · [Proof](entries/R040/R040.pdf#page=3) · [Scope](entries/R040/REVIEW.md) · [Sources](entries/R040/REFERENCES.md) · [Reproduction](entries/R040/REPRODUCE.md) · [Citation](entries/R040/CITATION.cff)

## Distributed computation

### [CC-01-R027 · Linear hashing and balanced simulation](entries/R027/README.md)

For q=2<sup>B</sup>>1 nodes and the full quadratic Majorana sector with even m, exact balance requires and suffices that m be a square and q divide its square root. Transverse-field Ising potential exchange reduces to a cut.

A single node is trivial. The premise uses the full independent generator set. A fixed parity sector needs a separate count. Cross-color tree gates, coupled terms and measured byte traffic are distinct metrics.

[Full paper](entries/R027/R027.pdf) · [Proof](entries/R027/R027.pdf#page=3) · [Scope](entries/R027/REVIEW.md) · [Sources](entries/R027/REFERENCES.md) · [Reproduction](entries/R027/REPRODUCE.md) · [Citation](entries/R027/CITATION.cff)

### [CC-01-R028 · Whole-row erasures and commutation tables](entries/R028/README.md)

Surviving λ-1 row losses requires each ordered axis pair at least λ times. For two internally commuting lists the minimum physical qubit count for a cross-commutation table A is its binary rank.

The square test is necessary. General capacity remains open. Repeated labels and zero-qubit identity are allowed. An all-ones table has rank one and constant communication cost zero. Deterministic communication upper bounds are separate.

[Full paper](entries/R028/R028.pdf) · [Proof](entries/R028/R028.pdf#page=3) · [Scope](entries/R028/REVIEW.md) · [Sources](entries/R028/REFERENCES.md) · [Reproduction](entries/R028/REPRODUCE.md) · [Citation](entries/R028/CITATION.cff)

### [CC-01-R069 · Certification, equality and tomography with hybrid messages](entries/R069/README.md)

Let kq≥2, Q=min(q,D), K=min(kQ<sup>2</sup>,DQ) and allow R public seeds. Certification and equality of two equal-size groups have proposed order D<sup>2</sup> max(1,D/√(KR))/(√(K) ε<sup>2</sup>). Tomography has order D<sup>4</sup>/(K ε<sup>2</sup>).

The converses here use ε≤1/16384. There is no feedback or preshared entanglement. Certification against a known reference and equality of two unknown states use different experiments.

[Full paper](entries/R069/R069.pdf) · [Proof](entries/R069/R069.pdf#page=2) · [Scope](entries/R069/REVIEW.md) · [Sources](entries/R069/REFERENCES.md) · [Reproduction](entries/R069/REPRODUCE.md) · [Citation](entries/R069/CITATION.cff)

### [CC-01-R071 · Distributed overlap and purity estimation](entries/R071/README.md)

Write K<sub>e</sub>=min(D<sup>2</sup>,k q<sup>2</sup>,D q e). With sufficient public randomness the proposed sample order for both tasks is max(ε<sup>-2</sup>, D/(K<sub>e</sub> ε<sup>2</sup>), D/(√(K<sub>e</sub>) ε)). Use independent sender–referee links and 0<ε≤1/1024.

Exclude k=q=1. The lower bound must handle distinct compression channels and the prescribed link independence. A multipartite preshared state or feedback would change the model.

[Full paper](entries/R071/R071.pdf) · [Proof](entries/R071/R071.pdf#page=2) · [Scope](entries/R071/REVIEW.md) · [Sources](entries/R071/REFERENCES.md) · [Reproduction](entries/R071/REPRODUCE.md) · [Citation](entries/R071/CITATION.cff)

### [CC-01-R072 · Heterogeneous resources and high-confidence tomography](entries/R072/README.md)

Without assistance the common-list certification quantity W sums pairwise products of the smaller U and smaller V. With independent star links the tomography resource sum S has threshold D<sup>2</sup>(D<sup>2</sup>+ln(1/δ))/ε<sup>2</sup>.

These are three statements with different assistance assumptions. The confidence tail requires a direct probability argument. An expectation bound alone cannot deliver it.

[Full paper](entries/R072/R072.pdf) · [Proof](entries/R072/R072.pdf#page=2) · [Scope](entries/R072/REVIEW.md) · [Sources](entries/R072/REFERENCES.md) · [Reproduction](entries/R072/REPRODUCE.md) · [Citation](entries/R072/CITATION.cff)

### [CC-01-R074 · One full-sample side and private randomness](entries/R074/README.md)

With n homogeneous compressed copies on one side and m full samples on the other, unknown-state equality additionally needs nm of order at least D<sup>4</sup>/(K ε<sup>4</sup>). Each one-sided threshold still applies. Use independent star links, kq≥2 and full trace norm error 0<ε≤1/16384.

Fixed bounded error, simultaneous one-way messages and no feedback. Independent links are allowed only in the corresponding assisted model. Correlations for the necessity argument need separate verification.

[Full paper](entries/R074/R074.pdf) · [Proof](entries/R074/R074.pdf#page=2) · [Scope](entries/R074/REVIEW.md) · [Sources](entries/R074/REFERENCES.md) · [Reproduction](entries/R074/REPRODUCE.md) · [Citation](entries/R074/CITATION.cff)

### [CC-01-R075 · Finite public seeds and dictionaries for overlap estimation](entries/R075/README.md)

For fixed small error, 2 ≤ k ≤ D classical labels and a uniform public seed with R values, the bounds agree in order when k<sup>4</sup> R ≤ D<sup>3</sup> or R ≥ √(k). The best admissible low-overlap dictionary achieves order D/log D.

A lower bound for every admissible dictionary and an upper bound for a suitably designed dictionary have different quantifiers. The intermediate regime remains open.

[Full paper](entries/R075/R075.pdf) · [Proof](entries/R075/R075.pdf#page=3) · [Scope](entries/R075/REVIEW.md) · [Sources](entries/R075/REFERENCES.md) · [Reproduction](entries/R075/REPRODUCE.md) · [Citation](entries/R075/CITATION.cff)

### [CC-01-R079 · Equality testing with two homogeneous budgets](entries/R079/README.md)

Assume each side permits a nonconstant output. On each side set U=min(q,D), V=min(kq,D), K=UV. Take W=min(U<sub>a</sub>,U<sub>b</sub>) min(V<sub>a</sub>,V<sub>b</sub>). The proposed threshold requires n<sup>2</sup> K<sub>a</sub>, m<sup>2</sup> K<sub>b</sub> and nmW all of order at least D<sup>4</sup>/ε<sup>4</sup>.

Each side is internally homogeneous. The model uses simultaneous one-way messages without preshared entanglement. The conclusion is restricted to homogeneous pairs.

[Full paper](entries/R079/R079.pdf) · [Proof](entries/R079/R079.pdf#page=2) · [Scope](entries/R079/REVIEW.md) · [Sources](entries/R079/REFERENCES.md) · [Reproduction](entries/R079/REPRODUCE.md) · [Citation](entries/R079/CITATION.cff)

### [CC-01-R081 · Equality testing for two heterogeneous budget lists](entries/R081/README.md)

Three large aggregate budgets and the naive cuts alone need not suffice. We give restricted criteria when all cross-list pairs are coordinatewise comparable or all are crossed.

The matching necessity uses ε≤c0/√(D) along with the uniform small-error assumption. Comparable-list necessity has an additive D<sup>6</sup> term. These are not matching bounds for arbitrary mixed lists or all fixed gaps.

[Full paper](entries/R081/R081.pdf) · [Proof](entries/R081/R081.pdf#page=2) · [Scope](entries/R081/REVIEW.md) · [Sources](entries/R081/REFERENCES.md) · [Reproduction](entries/R081/REPRODUCE.md) · [Citation](entries/R081/CITATION.cff)

## Clocks and combinatorics

### [CC-01-R041 · A graph test for shortest schedules](entries/R041/README.md)

For independent stationary sites on r-uniform requests, a q<sup>r</sup>-row schedule requires and, under the stated model, is realized by an a<sub>p</sub>-fold coloring with at most r a<sub>p</sub> colors for every prime exponent a<sub>p</sub> in q.

Heterogeneous alphabets require checking every edge's prime layers and the local state budgets. An ordinary coloring alone is insufficient.

[Full paper](entries/R041/R041.pdf) · [Proof](entries/R041/R041.pdf#page=2) · [Scope](entries/R041/REVIEW.md) · [Sources](entries/R041/REFERENCES.md) · [Reproduction](entries/R041/REPRODUCE.md) · [Citation](entries/R041/CITATION.cff)

### [CC-01-R042 · Visible memory and circular words](entries/R042/README.md)

For two-site shortest schedules the required uniform history length is three for alphabets 3 and 4, and two for the other q≥2. The odd-alphabet circular-word condition has exceptional pairs (3,2) and (3,3).

The two ternary exclusions need their complete finite searches. The composite alphabet four exception in the two-body problem is a different obstruction. Heterogeneous budgets have their own layer constraints.

[Full paper](entries/R042/R042.pdf) · [Proof](entries/R042/R042.pdf#page=2) · [Scope](entries/R042/REVIEW.md) · [Sources](entries/R042/REFERENCES.md) · [Reproduction](entries/R042/REPRODUCE.md) · [Citation](entries/R042/CITATION.cff)

### [CC-01-R043 · Visible memory versus hidden states](entries/R043/README.md)

Four six-setting stations can cover 1,296 rows with three visible symbols of history. The proposed optimal peak and total state counts are 216 and 534. With four symbols they are 162 and 390.

The constructive test is separate from minimizing the sum over all period assignments. The supplied divisor and network searches address the latter.

[Full paper](entries/R043/R043.pdf) · [Proof](entries/R043/R043.pdf#page=2) · [Scope](entries/R043/REVIEW.md) · [Sources](entries/R043/REFERENCES.md) · [Reproduction](entries/R043/REPRODUCE.md) · [Citation](entries/R043/CITATION.cff)

### [CC-01-R044 · Digit decoding for a fixed period](entries/R044/README.md)

Every exact cover at period N permits complete local digit decoding precisely when the sum over primes of min(2,v<sub>p</sub>(N)) is at most five. The first period admitting failure is 900.

The multi-site unique-intersection reduction and the description of maximal decoding paths require separate proof. Existence of failure at 900 allows other successful schedules there. No error in the earlier classification is asserted.

[Full paper](entries/R044/R044.pdf) · [Proof](entries/R044/R044.pdf#page=2) · [Scope](entries/R044/REVIEW.md) · [Sources](entries/R044/REFERENCES.md) · [Reproduction](entries/R044/REPRODUCE.md) · [Citation](entries/R044/CITATION.cff)

### [CC-01-R045 · Possible stopping points at fixed site sizes](entries/R045/README.md)

With total period N and station sizes q<sub>i</sub> there exists a tight cover permitting an early stop exactly when some q<sub>i</sub> and N/q<sub>i</sub> each have at least three distinct prime factors.

This is existential over covers. Universal termination is a different quantifier. At a prescribed later stop the residual square condition matters. Joint readout may impose separate alphabet restrictions.

[Full paper](entries/R045/R045.pdf) · [Proof](entries/R045/R045.pdf#page=2) · [Scope](entries/R045/REVIEW.md) · [Sources](entries/R045/REFERENCES.md) · [Reproduction](entries/R045/REPRODUCE.md) · [Citation](entries/R045/CITATION.cff)

## Covering and coding

### [CC-01-R046 · Deterministic coverage up to a weight budget](entries/R046/README.md)

For fixed permitted missing fraction δ, O(3<sup>w</sup>) rows suffice for the required fraction of fully covered supports simultaneously at every j≤w.

Construction time includes a 3<sup>min(m,n-m)</sup> term in the relevant regime. The row count is a coverage guarantee with a prescribed missing fraction.

[Full paper](entries/R046/R046.pdf) · [Proof](entries/R046/R046.pdf#page=2) · [Scope](entries/R046/REVIEW.md) · [Sources](entries/R046/REFERENCES.md) · [Reproduction](entries/R046/REPRODUCE.md) · [Citation](entries/R046/CITATION.cff)

### [CC-01-R047 · Projection coverage and faces of the cube](entries/R047/README.md)

For k≥1, j=n−k≥2 and 2<sup>j</sup> rows, the binary fraction of k-dimensional faces hit is at most 5/6+1/(3(k+1)). We discuss equality in the binary and ternary cases.

Potapov studies the same face-hitting object. The order of limits matters. This example does not settle all fixed dimensions. The remaining equality exclusions require the corresponding finite cases.

[Full paper](entries/R047/R047.pdf) · [Proof](entries/R047/R047.pdf#page=2) · [Scope](entries/R047/REVIEW.md) · [Sources](entries/R047/REFERENCES.md) · [Reproduction](entries/R047/REPRODUCE.md) · [Citation](entries/R047/CITATION.cff)

### [CC-01-R048 · Full-weight budgets and a missing-pattern exponent](entries/R048/README.md)

For ternary tables the claimed upper limit of R/O is below 1.26 and the lower limit of O/M exceeds 1.15. R is the expected-target budget for sampling without replacement, O the optimal budget and M the counting relaxation.

The median error has a variational upper bound. Decimal estimates such as 0.233 require interval certification before use as sharp bounds. The exact numerical value of the variational exponent remains open.

[Full paper](entries/R048/R048.pdf) · [Proof](entries/R048/R048.pdf#page=2) · [Scope](entries/R048/REVIEW.md) · [Sources](entries/R048/REFERENCES.md) · [Reproduction](entries/R048/REPRODUCE.md) · [Citation](entries/R048/CITATION.cff)

### [CC-01-R049 · A 17-bit counterexample for the binary erasure channel](entries/R049/README.md)

Six equiprobable messages, independent erasures at 3/4 and optimal decoding give error(A) - error(B) = 2959011/34359738368 > 0. This refutes Conjecture 55 in the 2018 journal version.

The finite counterexample establishes neither the proposed all-length selection rule for five and six messages nor Conjecture 54. In the 2014 Final Report the relevant five/six statement is Theorem 55 on PDF page 29. Theorem 52 there concerns three/four messages. The 2019 BSC correction has a different scope.

[Full paper](entries/R049/R049.pdf) · [Proof](entries/R049/R049.pdf#page=3) · [Scope](entries/R049/REVIEW.md) · [Sources](entries/R049/REFERENCES.md) · [Reproduction](entries/R049/REPRODUCE.md) · [Citation](entries/R049/CITATION.cff)

### [CC-01-R050 · Odd message counts and erasure-dependent optima](entries/R050/README.md)

For odd M = 2k + 1 ≥ 7 and lengths divisible by the binomial coefficient C(M,k), no binary code is optimal at every erasure probability. A star construction improves on the fair weak flip code at high erasure probabilities.

The two-coordinate deficit controls the leading difference near total erasure. The minimum-distance condition at low erasure rates supplies the second part of the proof. No classification at every intermediate erasure probability is asserted.

[Full paper](entries/R050/R050.pdf) · [Proof](entries/R050/R050.pdf#page=2) · [Scope](entries/R050/REVIEW.md) · [Sources](entries/R050/REFERENCES.md) · [Reproduction](entries/R050/REPRODUCE.md) · [Citation](entries/R050/CITATION.cff)

### [CC-01-R051 · Critical rank and the cost of reading a linear table](entries/R051/README.md)

For fixed field size q with m and n-m both diverging, the proposed optimal expected excess over seeing m distinct positions is n/(n-m) times the sum of 1/(q<sup>j</sup>-1) over j≥1, up to a vanishing error inside the multiplier.

The optimization and limit interchange require two tail bounds. Fixed codimension is excluded. The two erasure expansions assume 1/q<λ<1 and 1<λ<q respectively. The endpoints require new analysis.

[Full paper](entries/R051/R051.pdf) · [Proof](entries/R051/R051.pdf#page=2) · [Scope](entries/R051/REVIEW.md) · [Sources](entries/R051/REFERENCES.md) · [Reproduction](entries/R051/REPRODUCE.md) · [Citation](entries/R051/CITATION.cff)

### [CC-01-R052 · Extremal four-dimensional codes and ovoids](entries/R052/README.md)

For length q<sup>2</sup>+1, size q<sup>4</sup> and distance q<sup>2</sup>-q, there exist codes inequivalent to every additive code for prime powers q≥5. At q=3 every such code is equivalent to a linear code.

Gluing constructs examples. The converse requires a reconstruction argument for unrestricted codes. The quaternary slice condition leaves open other codes. The supplied flock checks address specified examples.

[Full paper](entries/R052/R052.pdf) · [Proof](entries/R052/R052.pdf#page=2) · [Scope](entries/R052/REVIEW.md) · [Sources](entries/R052/REFERENCES.md) · [Reproduction](entries/R052/REPRODUCE.md) · [Citation](entries/R052/CITATION.cff)

### [CC-01-R053 · A critical-window loss for one linear block](entries/R053/README.md)

For a fixed prime power q and fixed 0<p<1, let m=np+O(√n) as n tends to infinity. With q<sup>m</sup> rows, the mean coverage of independent uniform rows eventually exceeds the optimum single linear block for q=2,3. The comparison reverses for q≥4.

The reverse mean comparison does not preclude a better specific table. The comparison depends on a uniform error estimate for the optimal single-block expansion. Multiple blocks remain open.

[Full paper](entries/R053/R053.pdf) · [Proof](entries/R053/R053.pdf#page=2) · [Scope](entries/R053/REVIEW.md) · [Sources](entries/R053/REFERENCES.md) · [Reproduction](entries/R053/REPRODUCE.md) · [Citation](entries/R053/CITATION.cff)

### [CC-01-R054 · Rows for vanishing average miss probability](entries/R054/README.md)

For fixed 0 < ω < 3/4, let w = floor(ωn). Under the uniform distribution on Pauli strings of weight at most w, the minimum number of product measurements for mean miss probability at most δ is Θ(3<sup>w</sup> log(1/δ)) when δ tends to zero and δ ≥ n<sup>−C</sup> for a fixed C > 0.

The bound concerns average coverage. It requires the stated polynomial window for the error. It does not determine the zero-error optimum.

[Full paper](entries/R054/R054.pdf) · [Proof](entries/R054/R054.pdf#page=2) · [Scope](entries/R054/REVIEW.md) · [Sources](entries/R054/REFERENCES.md) · [Reproduction](entries/R054/REPRODUCE.md) · [Citation](entries/R054/CITATION.cff)

### [CC-01-R055 · A quaternary 256-row, 17-column exclusion](entries/R055/README.md)

Intersection strictly greater than 128 with the fixed elliptic code forces equality under the stated extremal parameters. One structural branch of the classification is excluded.

Exactly 128 is insufficient. The residual h=0 branch remains. Matching counts alone cannot settle existence of that branch.

[Full paper](entries/R055/R055.pdf) · [Proof](entries/R055/R055.pdf#page=2) · [Scope](entries/R055/REVIEW.md) · [Sources](entries/R055/REFERENCES.md) · [Reproduction](entries/R055/REPRODUCE.md) · [Citation](entries/R055/CITATION.cff)

### [CC-01-R097 · Redundant distance congruences and a nonlinear obstruction](entries/R097/README.md)

For integral unordered even-distance counts with the specified total, the designated modulo-eight condition is automatic. At length eight and size thirteen only three of five candidate profiles are realized.

A genuine code has the additional b6 obstruction. A redundancy for this congruence alone does not exhaust the proposed all-length lattice statement.

[Full paper](entries/R097/R097.pdf) · [Proof](entries/R097/R097.pdf#page=2) · [Scope](entries/R097/REVIEW.md) · [Sources](entries/R097/REFERENCES.md) · [Reproduction](entries/R097/REPRODUCE.md) · [Citation](entries/R097/CITATION.cff)

### [CC-01-R098 · Unique completion at binary Hamming lengths](entries/R098/README.md)

Put n=2<sup>t</sup>, t≥3 and A=2<sup>n-1</sup>/n. A binary distance-at-least-three code of length n-1 missing at most n/2-2 words from A is claimed to have a unique perfect completion.

n denotes the extended length. The example certifies sharpness at n=8. Completion, uniqueness and classification of boundary failures have separate proofs.

[Full paper](entries/R098/R098.pdf) · [Proof](entries/R098/R098.pdf#page=2) · [Scope](entries/R098/REVIEW.md) · [Sources](entries/R098/REFERENCES.md) · [Reproduction](entries/R098/REPRODUCE.md) · [Citation](entries/R098/CITATION.cff)

### [CC-01-R099 · The three largest maximal binary code sizes](entries/R099/README.md)

For n=2<sup>t</sup>≥32, length n-1 and A=2<sup>n-1</sup>/n, the proposed three largest sizes of inclusion-maximal single-error codes are A, A-n/2+1 and A-n+4.

Smaller nonmaximal codes can occupy intermediate sizes. The examples give existence. Excluding all intervening maximal codes and proving unique recovery need the full structural argument.

[Full paper](entries/R099/R099.pdf) · [Proof](entries/R099/R099.pdf#page=2) · [Scope](entries/R099/REVIEW.md) · [Sources](entries/R099/REFERENCES.md) · [Reproduction](entries/R099/REPRODUCE.md) · [Citation](entries/R099/CITATION.cff)

### [CC-01-R106 · Finite witnesses for maximal three-error correction](entries/R106/README.md)

The specified binary [45,26,7] and quantum [[28,4,7]] examples have syndrome covering radius six. Radius five misses targets.

Use the explicit column order in the local construction data. For Pauli syndrome evaluation exchange the X and Z halves in the symplectic pairing. The finite evidence supports these matrices without a global parameter claim.

[Full paper](entries/R106/R106.pdf) · [Proof](entries/R106/R106.pdf#page=2) · [Scope](entries/R106/REVIEW.md) · [Sources](entries/R106/REFERENCES.md) · [Reproduction](entries/R106/REPRODUCE.md) · [Citation](entries/R106/CITATION.cff)

### [CC-01-R107 · Stopping laws under check deletion](entries/R107/README.md)

For fixed order and the specified random starting ensemble, uniform admissible deletion and exhaustive best deletion each have a proposed two-point stopping law on adjacent ranks.

Among reachable inclusion-maximal endpoints, the optimized deletion rule retains as many independent checks as possible. The rank law depends on the field, starting rank and critical subsequence.

[Full paper](entries/R107/R107.pdf) · [Proof](entries/R107/R107.pdf#page=2) · [Scope](entries/R107/REVIEW.md) · [Sources](entries/R107/REFERENCES.md) · [Reproduction](entries/R107/REPRODUCE.md) · [Citation](entries/R107/CITATION.cff)

### [CC-01-R108 · Density transitions for syndrome subspaces](entries/R108/README.md)

Let B=2<sup>m</sup> with m sufficiently large and length free. Detect through s and hit targets with weight at most k. For fixed 3k≤s<4k the stated maximum is B/2+2<sup>w(k-floor(s/4)-1)</sup>-1 with w=1 for flips and w=2 for full Pauli errors.

A single map is scored by its nonzero targets. For a family of maps the covered set is their union after binary linear identification of the target spaces. Length is free.

[Full paper](entries/R108/R108.pdf) · [Proof](entries/R108/R108.pdf#page=2) · [Scope](entries/R108/REVIEW.md) · [Sources](entries/R108/REFERENCES.md) · [Reproduction](entries/R108/REPRODUCE.md) · [Citation](entries/R108/CITATION.cff)

### [CC-01-R113 · Completing approximate covers with disjoint representations](entries/R113/README.md)

Fix s,J. Assume constructible seeds at every large m with no short kernel, range Θ(m<sup>s</sup>) and O(m<sup>s-1</sup>) missed points. The proposed completion keeps the order and supplies J disjoint weight-s representations of each nonzero target.

This is a conditional construction. The seed existence and effective construction assumptions do not follow for arbitrary s from the completion step.

[Full paper](entries/R113/R113.pdf) · [Proof](entries/R113/R113.pdf#page=2) · [Scope](entries/R113/REVIEW.md) · [Sources](entries/R113/REFERENCES.md) · [Reproduction](entries/R113/REPRODUCE.md) · [Citation](entries/R113/CITATION.cff)

### [CC-01-R121 · Independent domination in fixed prime-power Hamming graphs](entries/R121/README.md)

For every fixed prime power q and all integer lengths n tending to infinity the proposed independent domination number is asymptotic to q<sup>n</sup>/(1+(q-1)n).

The alphabet size is fixed. The ordinary covering may have adjacent centers. Independent domination forbids them. The assertion is asymptotic and does not give exact finite-length optima.

[Full paper](entries/R121/R121.pdf) · [Proof](entries/R121/R121.pdf#page=3) · [Scope](entries/R121/REVIEW.md) · [Sources](entries/R121/REFERENCES.md) · [Reproduction](entries/R121/REPRODUCE.md) · [Citation](entries/R121/CITATION.cff)

## Quantum tomography

### [CC-01-R056 · Generic uniqueness under product Pauli settings](entries/R056/README.md)

The setting exponent g(α), with α=log₂(r)/n, equals α up to α=(log2 3)/2. This places the transition at rank 3<sup>n/2</sup> in the generic exact-probability problem.

The fixed nonzero spectrum extension uses r≤D/2. At full rank a flat prescribed spectrum gives a singleton orbit. Exact uniqueness alone supplies no noise stability.

[Full paper](entries/R056/R056.pdf) · [Proof](entries/R056/R056.pdf#page=3) · [Scope](entries/R056/REVIEW.md) · [Sources](entries/R056/REFERENCES.md) · [Reproduction](entries/R056/REPRODUCE.md) · [Citation](entries/R056/CITATION.cff)

### [CC-01-R060 · Sampled tomography of a typical eigenframe](entries/R060/README.md)

For fixed B≥2 and Haar eigenframes with maximum eigenvalue at most B/r and n<sup>-a</sup>≤ε≤1/64 in full trace norm, the proposed leading terms of log2 settings and log₂(copies times ε<sup>2</sup>) are n g(α) and n(1+α+g(α)).

A full-rank flat spectrum is already known. No uniform hardness for every prescribed spectrum follows. The estimates at the high-rank endpoint and in the polynomial-loss windows require separate arguments.

[Full paper](entries/R060/R060.pdf) · [Proof](entries/R060/R060.pdf#page=2) · [Scope](entries/R060/REVIEW.md) · [Sources](entries/R060/REFERENCES.md) · [Reproduction](entries/R060/REPRODUCE.md) · [Citation](entries/R060/CITATION.cff)

### [CC-01-R065 · Adaptive single-qubit tomography in the worst case](entries/R065/README.md)

For all n-qubit states, fixed success probability strictly between one half and one and half trace norm error 0<ε≤ε₀<2/(3 π), the proposed copy complexity is Θ(10<sup>n</sup>/ε<sup>2</sup>). Each copy is measured with effects separable across its qubits. Only the classical history passes between copies.

The proposed improvement removes the √n loss in the adaptive lower bound. It needs spectral control, integrability at the cutoff, conditional cancellation of scores and uniform estimates as ε tends to zero. Numerical tests of a finite ensemble do not establish these uniform estimates.

[Full paper](entries/R065/R065.pdf) · [Proof](entries/R065/R065.pdf#page=3) · [Scope](entries/R065/REVIEW.md) · [Sources](entries/R065/REFERENCES.md) · [Reproduction](entries/R065/REPRODUCE.md) · [Citation](entries/R065/CITATION.cff)

### [CC-01-R066 · Tomography with a budget of pairs](entries/R066/README.md)

Allow any matching of at most m disjoint pairs per copy, with no graph restriction. The proposed criterion for the order 8<sup>n</sup>/ε<sup>2</sup> is n-2m=O(√(n)). Fixed blocks have a separate product design formula. Use half trace norm and 0<ε≤ε₀<2/(3π).

The hardware matching family must be downward closed. The exact design functional and the constant multiplying sample complexity are distinct. A bound for a fixed weight and budget alone does not imply a uniform estimate in both parameters.

[Full paper](entries/R066/R066.pdf) · [Proof](entries/R066/R066.pdf#page=2) · [Scope](entries/R066/REVIEW.md) · [Sources](entries/R066/REFERENCES.md) · [Reproduction](entries/R066/REPRODUCE.md) · [Citation](entries/R066/CITATION.cff)

### [CC-01-R067 · Measurement design for testing versus tomography](entries/R067/README.md)

The fixed product-Pauli testing coefficient at the maximally mixed state is √(28<sup>n</sup>-1), while the tomography design value is 10<sup>n</sup>-1. Fixed, limited-public-seed and adaptive tests have different converses.

For a general full-rank target σ the local assertion assumes ε≤10<sup>-8</sup> times its least eigenvalue. The bound cannot be continued to a singular target at fixed error.

[Full paper](entries/R067/R067.pdf) · [Proof](entries/R067/R067.pdf#page=2) · [Scope](entries/R067/REVIEW.md) · [Sources](entries/R067/REFERENCES.md) · [Reproduction](entries/R067/REPRODUCE.md) · [Citation](entries/R067/CITATION.cff)

## Nonlocal stabilizer entropy

### [CC-01-R057 · A fourth moment for one operator and exterior projections](entries/R057/README.md)

For nonnegative spectra with descents only at powers of two or one below them, sorted computational order is proposed to maximize the one-operator fourth moment. A rank b=2<sup>k</sup>-1 projector satisfies F≤b(b<sup>2</sup>-b+1).

The separate seven-vector statement assumes B<sub>01</sub> and B<sub>02</sub> at most two. A projection bound alone does not establish bipartite entropy optimization.

[Full paper](entries/R057/R057.pdf) · [Proof](entries/R057/R057.pdf#page=2) · [Scope](entries/R057/REVIEW.md) · [Sources](entries/R057/REFERENCES.md) · [Reproduction](entries/R057/REPRODUCE.md) · [Citation](entries/R057/CITATION.cff)

### [CC-01-R058 · A proposed sub-bit approximation for E27](entries/R058/README.md)

For arbitrary bipartite qubit registers and Schmidt spectra the claimed entropy loss of sorted computational pairing is at most log₂(500/251), approximately 0.994241 bits.

The arithmetic and the full grid covering are different checks. The entry includes supporting scripts. No independent replay of the entire interval cover or public Lean development is claimed.

[Full paper](entries/R058/R058.pdf) · [Proof](entries/R058/R058.pdf#page=3) · [Scope](entries/R058/REVIEW.md) · [Sources](entries/R058/REFERENCES.md) · [Reproduction](entries/R058/REPRODUCE.md) · [Citation](entries/R058/CITATION.cff)

### [CC-01-R059 · Rank-eight and rank-nine Schmidt spectra](entries/R059/README.md)

The proposed sorted-pairing optimum covers ranks eight and nine with at most four qubits per side. Rank nine therefore needs four qubits on both sides. For arbitrary registers the rank-eight statement covers specified spectral families.

Xiao's rank-seven project and the E27 record cover rank seven on general registers and all spectra through three qubits per side. Those regimes carry no new claim here. No unrestricted arbitrary-register rank-eight or rank-nine claim is made.

[Full paper](entries/R059/R059.pdf) · [Proof](entries/R059/R059.pdf#page=3) · [Scope](entries/R059/REVIEW.md) · [Sources](entries/R059/REFERENCES.md) · [Reproduction](entries/R059/REPRODUCE.md) · [Citation](entries/R059/CITATION.cff)

### [CC-01-R073 · Five exceptional amplitudes and a relaxation gap](entries/R073/README.md)

After equalizing register dimensions by padding, sorted Schmidt pairing is proposed to be optimal when at most five amplitudes differ from a common value. Deviations can have either sign or be zero entries.

Further zero padding can change the hypothesis. A larger relaxed optimum is a limitation of those inequalities. It gives no counterexample for a physical frame.

[Full paper](entries/R073/R073.pdf) · [Proof](entries/R073/R073.pdf#page=3) · [Scope](entries/R073/REVIEW.md) · [Sources](entries/R073/REFERENCES.md) · [Reproduction](entries/R073/REPRODUCE.md) · [Citation](entries/R073/CITATION.cff)

## Finite fields and tensors

### [CC-01-R061 · Affine projections and strength-three covering arrays](entries/R061/README.md)

For s,m≥2, in the stated extension-field projection class at least s(m-1)+1 maps are required to preserve every affine basis somewhere. Equality in this class requires and suffices that q≥s(m-1).

The comparison is with the specified table, without a current record claim. Checking every triple and every word in a generated design is stronger than comparing dimensions. The field-size necessity is restricted to the projection model.

[Full paper](entries/R061/R061.pdf) · [Proof](entries/R061/R061.pdf#page=2) · [Scope](entries/R061/REVIEW.md) · [Sources](entries/R061/REFERENCES.md) · [Reproduction](entries/R061/REPRODUCE.md) · [Citation](entries/R061/CITATION.cff)

### [CC-01-R062 · Rigidity of shortest multiplication algorithms](entries/R062/README.md)

For s,m≥2 the stated multilinear rank of s-input multiplication in the degree-m extension over F<sub>q</sub> is at least s(m-1)+1. The proposed equality criterion is q≥s(m-1).

The interpolation construction is standard. The converse requires rigidity up to the allowed input and output basis changes and a proof of necessity. The upper construction alone does not prove either.

[Full paper](entries/R062/R062.pdf) · [Proof](entries/R062/R062.pdf#page=3) · [Scope](entries/R062/REVIEW.md) · [Sources](entries/R062/REFERENCES.md) · [Reproduction](entries/R062/REPRODUCE.md) · [Citation](entries/R062/CITATION.cff)

### [CC-01-R063 · A counting obstruction for ordinary binary tensor rank](entries/R063/README.md)

Under ordinary tensor rank over F2, the even and odd formulas in the publisher abstract undercount the maximum for orders n≥15. At n=24 the proposed 354,294 summands can encode at most 13,817,466 bits.

This statement is conditional on the domain and rank convention of the abstract. Full publisher text was unavailable. Counting proves existence without giving an explicit tensor, a precise maximum or a diagnosis of an error in a particular proof.

[Full paper](entries/R063/R063.pdf) · [Proof](entries/R063/R063.pdf#page=2) · [Scope](entries/R063/REVIEW.md) · [Sources](entries/R063/REFERENCES.md) · [Reproduction](entries/R063/REPRODUCE.md) · [Citation](entries/R063/CITATION.cff)

### [CC-01-R064 · Five- and six-input products over F4](entries/R064/README.md)

The proposed nonsymmetric ranks over F2 are 15 and 24, respectively. These count pure terms of a multilinear map.

Feasible supports give upper bounds. Ruling out 14 and 23 requires the lower argument and complete orbit coverage, including the 14,580-support step. This cost does not count arithmetic gates with shared subexpressions.

[Full paper](entries/R064/R064.pdf) · [Proof](entries/R064/R064.pdf#page=2) · [Scope](entries/R064/REVIEW.md) · [Sources](entries/R064/REFERENCES.md) · [Reproduction](entries/R064/REPRODUCE.md) · [Citation](entries/R064/CITATION.cff)

### [CC-01-R068 · Growth of a restricted multiplication recursion](entries/R068/README.md)

Among the specified grouping recursions processing at most six inputs per step, the proposed optimal growth root solves λ<sup>6</sup>=18+3 λ and is about 1.687126.

An improved finite length, optimality within the restricted recursion and unrestricted asymptotic growth are three different statements. Only the middle one has this optimality claim.

[Full paper](entries/R068/R068.pdf) · [Proof](entries/R068/R068.pdf#page=2) · [Scope](entries/R068/REVIEW.md) · [Sources](entries/R068/REFERENCES.md) · [Reproduction](entries/R068/REPRODUCE.md) · [Citation](entries/R068/CITATION.cff)

### [CC-01-R070 · Seven and eight inputs and the price of symmetry](entries/R070/README.md)

The bounds are 39≤M7≤41 and M8≤69. A required transposition raises the seven-input minimum to 42. The 39-term order-three symmetry is excluded in the prescribed action.

Trace order exceeds the number of multiplication inputs by one. A restricted symmetry obstruction cannot close the unrestricted interval 39 to 41. The two upper constructions need separate support checks.

[Full paper](entries/R070/R070.pdf) · [Proof](entries/R070/R070.pdf#page=2) · [Scope](entries/R070/REVIEW.md) · [Sources](entries/R070/REFERENCES.md) · [Reproduction](entries/R070/REPRODUCE.md) · [Citation](entries/R070/CITATION.cff)

## Optical channels

### [CC-01-R077 · From coherent probes to energy-constrained inputs](entries/R077/README.md)

In a fixed number of modes let H=ln(1/η), n=max(1,H/ln(e+H/L)). If outputs differ by at most η on coherent probes of brightness at most L, the worst full trace norm discrepancy at energy E has order min(2,η+√(E/n)).

At E=0 the input is vacuum and separates from any reference. The deterministic output bound is η there. Probe peak L, input energy E and statistical risk are separate quantities.

[Full paper](entries/R077/R077.pdf) · [Proof](entries/R077/R077.pdf#page=2) · [Scope](entries/R077/REVIEW.md) · [Sources](entries/R077/REFERENCES.md) · [Reproduction](entries/R077/REPRODUCE.md) · [Citation](entries/R077/CITATION.cff)

### [CC-01-R078 · How many brightness levels resolve a photon response](entries/R078/README.md)

For single-mode order J≥1, at most m≤J intensities cannot guarantee arbitrary accuracy. With fixed m>J, fixed peak and fixed risk the proposed query order is ε<sup>-2-2J/(m-J)</sup>.

Number of distinct settings, peak intensity, risk and calls are distinct resources. The six-point bound is an achievable rate. Its optimality is unassigned.

[Full paper](entries/R078/R078.pdf) · [Proof](entries/R078/R078.pdf#page=2) · [Scope](entries/R078/REVIEW.md) · [Sources](entries/R078/REFERENCES.md) · [Reproduction](entries/R078/REPRODUCE.md) · [Citation](entries/R078/CITATION.cff)

### [CC-01-R080 · Number of coherent settings needed for extrapolation](entries/R080/README.md)

Put H = ln(1/η) and n = max(1,H/ln(e+H/L)), where η is the error and L is the brightness cap. With d fixed modes, a list serving every energy budget at a sufficiently large fixed error multiplier requires order n<sup>2d</sup> settings. Fixing positive E and a positive brightness cap in advance gives order n<sup>d</sup> ln n.

Quantifier order is essential. The universal list is selected before E is known. The setting count does not include repeated calls needed to estimate outputs.

[Full paper](entries/R080/R080.pdf) · [Proof](entries/R080/R080.pdf#page=2) · [Scope](entries/R080/REVIEW.md) · [Sources](entries/R080/REFERENCES.md) · [Reproduction](entries/R080/REPRODUCE.md) · [Citation](entries/R080/CITATION.cff)

### [CC-01-R082 · Logarithmic cost of optical channel equality](entries/R082/README.md)

Fix finitely many input modes, finite output dimension at least two, energy E>0 and fixed risk 0<α≤1/4. With full trace norm error ε the proposed leading terms of ln T are 16E/ε<sup>2</sup> at unlimited brightness and 32E ln(1/ε)/ε<sup>2</sup> at a fixed positive peak.

Equivalence of logarithms leaves subleading exponential factors undetermined. The single-mode refinement below cannot supply the entire multimode leading-order proof.

[Full paper](entries/R082/R082.pdf) · [Proof](entries/R082/R082.pdf#page=2) · [Scope](entries/R082/REVIEW.md) · [Sources](entries/R082/REFERENCES.md) · [Reproduction](entries/R082/REPRODUCE.md) · [Citation](entries/R082/CITATION.cff)

### [CC-01-R083 · Second order for one mode and two photon bands](entries/R083/README.md)

At unrestricted probe brightness, fixed positive E and fixed finite output dimension q≥2, with 0<α≤1/4, put K=16E/ε<sup>2</sup> and A=ln(1/α). The proposed expansion is ln(T/A)=K+rₘᵢₓ √(K)+o(√(K)).

The two-band certificate supplies a lower witness. The asymptotic reduction and the specified exchange transition have separate hypotheses. The best general mixing coefficient is not obtained by rounding the example.

[Full paper](entries/R083/R083.pdf) · [Proof](entries/R083/R083.pdf#page=2) · [Scope](entries/R083/REVIEW.md) · [Sources](entries/R083/REFERENCES.md) · [Reproduction](entries/R083/REPRODUCE.md) · [Citation](entries/R083/CITATION.cff)

## Local discrimination and communication

### [CC-01-R084 · Optimal feedback gain at equal priors](entries/R084/README.md)

For a finite equiprobable set of single-copy maximally entangled two-qubit pure states, the proposed maximum additive feedback gain is about 0.00883770, with regular tetrahedral axes achieving equality.

The upper bound must hold for arbitrary sets. Describing all equality cases requires an additional argument. The deletion argument must handle nearly degenerate configurations. The gain is a difference of optimal success probabilities.

[Full paper](entries/R084/R084.pdf) · [Proof](entries/R084/R084.pdf#page=2) · [Scope](entries/R084/REVIEW.md) · [Sources](entries/R084/REFERENCES.md) · [Reproduction](entries/R084/REPRODUCE.md) · [Citation](entries/R084/CITATION.cff)

### [CC-01-R085 · Unequal priors, guesses and geometric constraints](entries/R085/README.md)

Only the m ordinary states share a prior q. The orthogonal exceptional state has prior p, with p+mq=1. Optimizing the priors gives maximum gain about 0.0095945075. Four nonzero decisions after a message may be necessary.

The example supplies a lower bound for the unrestricted optimum. No exact value for arbitrary priors follows. The upper argument and the restricted equality cases require separate comparison.

[Full paper](entries/R085/R085.pdf) · [Proof](entries/R085/R085.pdf#page=2) · [Scope](entries/R085/REVIEW.md) · [Sources](entries/R085/REFERENCES.md) · [Reproduction](entries/R085/REPRODUCE.md) · [Citation](entries/R085/CITATION.cff)

### [CC-01-R086 · Two limiting behaviors for four-state discrimination](entries/R086/README.md)

In one four-state example every finite-round optimum falls short of S but order log(1/ε) rounds approach it to ε. In a second example even the closure stays strictly below S.

Han, Theorem 7 on page 8, already exhibits strict separation for an irregular example. Compare the full input, explicit gap and convergence rate separately. No priority is claimed for the separation phenomenon.

[Full paper](entries/R086/R086.pdf) · [Proof](entries/R086/R086.pdf#page=2) · [Scope](entries/R086/REVIEW.md) · [Sources](entries/R086/REFERENCES.md) · [Reproduction](entries/R086/REPRODUCE.md) · [Citation](entries/R086/CITATION.cff)

### [CC-01-R089 · Parallel measurement and the Cohen channel](entries/R089/README.md)

With the prescribed first sender, for the labelled four-output instrument and unlabelled Cohen channel the proposed optimal half diamond error at k copies and m messages is 1-exp(-Θ(k γ<sup>m</sup>)). The respective bases are q and (Q ε)<sup>1/4</sup>.

No preshared entanglement. Exact multiplication concerns labelled squared fidelity at fixed first speaker. The asymptotic diamond estimate is a different assertion.

[Full paper](entries/R089/R089.pdf) · [Proof](entries/R089/R089.pdf#page=2) · [Scope](entries/R089/REVIEW.md) · [Sources](entries/R089/REFERENCES.md) · [Reproduction](entries/R089/REPRODUCE.md) · [Citation](entries/R089/CITATION.cff)

## Classical protocols

### [CC-01-R087 · Exact tails for private four-output sampling](entries/R087/README.md)

For independent uniform inputs and symmetric bias a, one geometric protocol optimizes every completion deadline under almost sure completion. Its expected message count is 2+1/(2a).

Each optimization has its own feasible set. An abandoned branch supplies no exact sample. Asymmetric inputs and the information cost of a deadline require separate formulas.

[Full paper](entries/R087/R087.pdf) · [Proof](entries/R087/R087.pdf#page=3) · [Scope](entries/R087/REVIEW.md) · [Sources](entries/R087/REFERENCES.md) · [Reproduction](entries/R087/REPRODUCE.md) · [Citation](entries/R087/CITATION.cff)

### [CC-01-R088 · Parallel deadlines for joint sampling](entries/R088/README.md)

Fix the first speaker and independent input pairs. Require the exact product output law on every input, conditional independence of the public transcript and the inputs given the output vector, and almost sure termination. A coordinate finishes when the public transcript first determines its output. The maximum probability of meeting every deadline and the minimum probability of missing every deadline each factor into the corresponding one-task optima.

A message may jointly address many tasks. Cost counts messages regardless of their bit lengths. Rigidity of an average-optimal protocol need not hold for arbitrary protocols.

[Full paper](entries/R088/R088.pdf) · [Proof](entries/R088/R088.pdf#page=2) · [Scope](entries/R088/REVIEW.md) · [Sources](entries/R088/REFERENCES.md) · [Reproduction](entries/R088/REPRODUCE.md) · [Citation](entries/R088/CITATION.cff)

### [CC-01-R090 · A Chernoff exponent for public transcript simulation](entries/R090/README.md)

Fix the first speaker and message count m before taking k to infinity. With the observer seeing both inputs and every message, the optimized interior Chernoff coefficients multiply.

For zero messages and 0<a≤√3/2 the optimum is the limit as α tends to one from below. For √3/2<a<1 it is attained in the interior. The polynomial factor for m≥2 remains undetermined.

[Full paper](entries/R090/R090.pdf) · [Proof](entries/R090/R090.pdf#page=3) · [Scope](entries/R090/REVIEW.md) · [Sources](entries/R090/REFERENCES.md) · [Reproduction](entries/R090/REPRODUCE.md) · [Citation](entries/R090/CITATION.cff)

### [CC-01-R091 · Semi-honest feasibility without shared setup under a fixed worst-case message bound](entries/R091/README.md)

For finite alphabets, symmetric targets, semi-honest parties, private coins and no shared setup, feasibility including equality at the error threshold is Turing decidable for rational or real algebraic input and a given worst-case round cap.

Arbitrary real parameters need exact real comparisons. There is no unbounded-round or efficient-algorithm claim. For zero messages and a fair common target, allowing disagreement costs √(2)-1, forced agreement costs 1/2 and a preshared fair bit costs zero.

[Full paper](entries/R091/R091.pdf) · [Proof](entries/R091/R091.pdf#page=3) · [Scope](entries/R091/REVIEW.md) · [Sources](entries/R091/REFERENCES.md) · [Reproduction](entries/R091/REPRODUCE.md) · [Citation](entries/R091/CITATION.cff)

### [CC-01-R092 · Two limits for statistical simulation](entries/R092/README.md)

For q=(1−a)/(1+a), the one-copy error is of order q<sup>m</sup> for fixed a. As kq<sup>m</sup> diverges and kq<sup>2m</sup> tends to zero, the minimax error tends to 1/3 if real outputs may disagree and both simulators may change the ideal label in the local output field. Real agreement or mandatory label fidelity for either simulator gives a limit of 1/2.

Real disagreement and simulator label fidelity are separate constraints. The error uses three worst-input total variation comparisons.

[Full paper](entries/R092/R092.pdf) · [Proof](entries/R092/R092.pdf#page=3) · [Scope](entries/R092/REVIEW.md) · [Sources](entries/R092/REFERENCES.md) · [Reproduction](entries/R092/REPRODUCE.md) · [Citation](entries/R092/CITATION.cff)

## Quantum queries

### [CC-01-R093 · Finite exceptions at the symmetric query limit](entries/R093/README.md)

For fixed exact budget T and a nonconstant symmetric promise on exactly 2T+1 weights, only finitely many cases beyond generalized Deutsch-Jozsa and complements are proposed. At T≥2 the list size is at most T<sup>O(T)</sup>.

The bound counts exceptions. Running time and complete regeneration of the general list are separate matters. This example is a partial function.

[Full paper](entries/R093/R093.pdf) · [Proof](entries/R093/R093.pdf#page=2) · [Scope](entries/R093/REVIEW.md) · [Sources](entries/R093/REFERENCES.md) · [Reproduction](entries/R093/REPRODUCE.md) · [Citation](entries/R093/CITATION.cff)

### [CC-01-R094 · Minority labels on at most thirteen weight layers](entries/R094/README.md)

On 2N bits let the minority label occupy m+1≤13 weights with m<N. The proposed exact N-query cases have weights N-m,N-m+2,...,N+m. Each different fixed offset set can attain equality at most at 2m lengths.

The sufficiency construction comes from the earlier proof included with this entry. The full set of exclusions through m=12 has not received an independent replay here. Both labels may be interchanged consistently.

[Full paper](entries/R094/R094.pdf) · [Proof](entries/R094/R094.pdf#page=2) · [Scope](entries/R094/REVIEW.md) · [Sources](entries/R094/REFERENCES.md) · [Reproduction](entries/R094/REPRODUCE.md) · [Citation](entries/R094/CITATION.cff)

### [CC-01-R095 · Truncated parity and the 36-bit classification](entries/R095/README.md)

Accept d,d+2,...,2N-d for d in {2,3,4,5} and N≥d. The stated exact adaptive quantum, nonadaptive quantum and deterministic classical costs are N, 2N-1 and 2N.

The classification through positive even lengths up to 36 is separate. The figure 66,190 is the manuscript's exclusion count. The enumeration scripts have their own hashes and are not represented as independently rerun.

[Full paper](entries/R095/R095.pdf) · [Proof](entries/R095/R095.pdf#page=3) · [Scope](entries/R095/REVIEW.md) · [Sources](entries/R095/REFERENCES.md) · [Reproduction](entries/R095/REPRODUCE.md) · [Citation](entries/R095/CITATION.cff)

### [CC-01-R096 · Backward moments and high-order signs](entries/R096/README.md)

A random-subset moment representation supports strict negative definiteness on modes of order at least d-1. The extension of an earlier linear-mode sign changes at N=7.

Separating low and high orders repairs the use of the sign. The remaining low-order inequalities for d≥6 are unresolved here. No all-length classification follows.

[Full paper](entries/R096/R096.pdf) · [Proof](entries/R096/R096.pdf#page=3) · [Scope](entries/R096/REVIEW.md) · [Sources](entries/R096/REFERENCES.md) · [Reproduction](entries/R096/REPRODUCE.md) · [Citation](entries/R096/CITATION.cff)

## Quantum error correction

### [CC-01-R100 · Maximal dimensions with many computational basis vectors](entries/R100/README.md)

For n=2<sup>t</sup>≥32 there are n-1 physical qubits. Let A=2<sup>n-1</sup>/n. A maximal single-X-error correcting subspace containing at least A-n+2 computational basis states can have dimension A or any integer from A-n+2 through A-n/2+2.

Containing the specified number of basis states is stronger than a dimension lower bound. Maximality tests all complex extensions. Correction of all single-site Paulis is outside this statement.

[Full paper](entries/R100/R100.pdf) · [Proof](entries/R100/R100.pdf#page=2) · [Scope](entries/R100/REVIEW.md) · [Sources](entries/R100/REFERENCES.md) · [Reproduction](entries/R100/REPRODUCE.md) · [Citation](entries/R100/CITATION.cff)

### [CC-01-R101 · One dimension short and still unextendible](entries/R101/README.md)

For p=2<sup>t</sup>-1≥15 and A=2<sup>p</sup>/(p+1), a phase conflict yields an inclusion-maximal single-flip code of dimension A-1.

For the specified affine block class the lower endpoint is 4 times 2<sup>p</sup>/(p+1)<sup>2</sup>, equal to 512 at p=15.

[Full paper](entries/R101/R101.pdf) · [Proof](entries/R101/R101.pdf#page=2) · [Scope](entries/R101/REVIEW.md) · [Sources](entries/R101/REFERENCES.md) · [Reproduction](entries/R101/REPRODUCE.md) · [Citation](entries/R101/CITATION.cff)

### [CC-01-R102 · The full spectrum for single bit flips](entries/R102/README.md)

At p=2<sup>t</sup>-1 with t≥4, every integer from one through 2<sup>p</sup>/(p+1) is proposed as a complex dimension of a maximal code correcting one X error. This gives 1 through 2,048 for p=15.

Away from Hamming lengths only bounds are given. The endpoint check is separate from verifying every interior construction.

[Full paper](entries/R102/R102.pdf) · [Proof](entries/R102/R102.pdf#page=2) · [Scope](entries/R102/REVIEW.md) · [Sources](entries/R102/REFERENCES.md) · [Reproduction](entries/R102/REPRODUCE.md) · [Citation](entries/R102/CITATION.cff)

### [CC-01-R103 · The sharp fourth moment of a two-local Pauli sum](entries/R103/README.md)

Let p≥3, n=p+1 and H be a nonzero traceless real combination of one- and two-site Pauli terms. For normalized trace τ the stated upper bound on τ(H<sup>4</sup>)/τ(H<sup>2</sup>)<sup>2</sup> is (15n<sup>2</sup>-63n+68)/(n(n-1)).

The identity coefficient is excluded. The diagonal example gives sharpness. Controlling noncommuting terms and identifying every equality case require the coefficient-compression proof.

[Full paper](entries/R103/R103.pdf) · [Proof](entries/R103/R103.pdf#page=3) · [Scope](entries/R103/REVIEW.md) · [Sources](entries/R103/REFERENCES.md) · [Reproduction](entries/R103/REPRODUCE.md) · [Citation](entries/R103/CITATION.cff)

### [CC-01-R104 · Small maximal pure codes correcting one or two errors](entries/R104/README.md)

For t=1,2 and sufficiently large physical length p, the claimed smallest maximal pure dimension is Θ(2<sup>p</sup>/p<sup>2t</sup>) for bit flips and for all Pauli errors.

The example has dimension 2<sup>290</sup>. Optimal leading constants for maximal pure codes remain open. If degeneracy and dimension one are allowed, the minimum maximal dimension is one.

[Full paper](entries/R104/R104.pdf) · [Proof](entries/R104/R104.pdf#page=3) · [Scope](entries/R104/REVIEW.md) · [Sources](entries/R104/REFERENCES.md) · [Reproduction](entries/R104/REPRODUCE.md) · [Citation](entries/R104/CITATION.cff)

### [CC-01-R105 · A gain from extensions outside the stabilizer class](entries/R105/README.md)

For correction of one error at an arbitrary position, two codes on 172 physical and 158 logical qubits have stabilizer extension limit 2K. The complex extension optima are 5K/2 and 3K for initial dimension K.

The matrix audit and the analytical cross-operator upper bounds are distinct. The comparison retains the original code. It does not optimize all codes at the given length.

[Full paper](entries/R105/R105.pdf) · [Proof](entries/R105/R105.pdf#page=2) · [Scope](entries/R105/REVIEW.md) · [Sources](entries/R105/REFERENCES.md) · [Reproduction](entries/R105/REPRODUCE.md) · [Citation](entries/R105/CITATION.cff)

### [CC-01-R109 · Exactly five missing syndromes at fixed length](entries/R109/README.md)

Let m≥11 and N=2<sup>m-1</sup>. For N physical qubits and detection through weight six, the claimed maximum number of nonzero m-subspace targets hit by one or two errors is N-5.

At m=11 the shortest binary translation construction reaching the same count uses 2,037 positions. This length is specific to the binary comparison. Matrix replay gives the lower witness.

[Full paper](entries/R109/R109.pdf) · [Proof](entries/R109/R109.pdf#page=2) · [Scope](entries/R109/REVIEW.md) · [Sources](entries/R109/REFERENCES.md) · [Reproduction](entries/R109/REPRODUCE.md) · [Citation](entries/R109/CITATION.cff)

### [CC-01-R110 · Coherent extensions retaining a fixed initial code](entries/R110/README.md)

Minimize the increment among inclusion-maximal correcting extensions containing the initial code. With high probability in the near-covering model, for realized h≥2 and short-error occupancy λ, the coherent increment has order Θ(K/(h λ)). Separate syndrome additions cost Θ(K/λ). Preserving linear or stabilizer structure costs K.

The branches h=0 and h=1 are separate. The reported 4,096 is achievable. It is not certified as the exact minimum. Testing the saved witness and searching for it have different costs.

[Full paper](entries/R110/R110.pdf) · [Proof](entries/R110/R110.pdf#page=3) · [Scope](entries/R110/REVIEW.md) · [Sources](entries/R110/REFERENCES.md) · [Reproduction](entries/R110/REPRODUCE.md) · [Citation](entries/R110/CITATION.cff)

### [CC-01-R111 · Removing the logarithm for sparse random initial codes](entries/R111/README.md)

Fix 1≤s≤7 and δ>0. Let D count nonzero short errors and (1+δ) log₂ D≤a≤n. With high probability the minimum total size among inclusion-maximal correcting extensions retaining the random initial code is Θ(2<sup>n</sup>/D), with purity required in the quantum model.

The comparison with deletion alone, of order 2<sup>n</sup> ln n/D, additionally assumes a≤n<sup>1-ε</sup> for fixed ε>0. The objective is total size among maximal extensions. Commutation conditioning requires a local avoidance argument.

[Full paper](entries/R111/R111.pdf) · [Proof](entries/R111/R111.pdf#page=2) · [Scope](entries/R111/REVIEW.md) · [Sources](entries/R111/REFERENCES.md) · [Reproduction](entries/R111/REPRODUCE.md) · [Citation](entries/R111/CITATION.cff)

### [CC-01-R112 · Small maximal distance-six through distance-eight codes](entries/R112/README.md)

For each fixed s in {5,6,7}, the minimum size among maximal codes, with purity in the quantum model, is Θ(2<sup>n</sup>/n<sup>s</sup>) for every sufficiently large n. The constructions have distance s+1 and syndrome radius s.

The experiment tests only the seed. The construction also requires a completion step, a derandomization argument and, for the stabilizer variant, simultaneous commutation. No practical length threshold, sharp constant or extension to s≥8 is certified.

[Full paper](entries/R112/R112.pdf) · [Proof](entries/R112/R112.pdf#page=3) · [Scope](entries/R112/REVIEW.md) · [Sources](entries/R112/REFERENCES.md) · [Reproduction](entries/R112/REPRODUCE.md) · [Citation](entries/R112/CITATION.cff)

### [CC-01-R122 · Maximal pure detecting codes need not span](entries/R122/README.md)

A 27-qubit pure detecting code has dimension 2<sup>20</sup> and error span fraction 75/128 yet permits no strict complex extension. Separately the proposed minimum dimension is (1/2+O(n<sup>-1/3</sup>)) 2<sup>n</sup>/(1+nu n), for nu=1 or 3.

Maximality is by inclusion. The model detects a single X or all single Paulis, according to nu. It is distinct from arbitrary single-error correction. The finite witness does not prove the asymptotic constant or give a general efficient encoder.

[Full paper](entries/R122/R122.pdf) · [Proof](entries/R122/R122.pdf#page=3) · [Scope](entries/R122/REVIEW.md) · [Sources](entries/R122/REFERENCES.md) · [Reproduction](entries/R122/REPRODUCE.md) · [Citation](entries/R122/CITATION.cff)

### [CC-01-R123 · The asymptotic cost of a fixed stabilizer basis](entries/R123/README.md)

In the pure codeword-stabilized class, maximality forces coverage by the code and single-error images. The proposed ratio of the two minimum maximal dimensions, restricted over unrestricted, tends to two.

The restricted and unrestricted minima are optimized separately at each length. The comparison requires the asymptotic lower and upper bounds for unrestricted pure codes, with leading constant one half. Individual codes need not have this ratio.

[Full paper](entries/R123/R123.pdf) · [Proof](entries/R123/R123.pdf#page=3) · [Scope](entries/R123/REVIEW.md) · [Sources](entries/R123/REFERENCES.md) · [Reproduction](entries/R123/REPRODUCE.md) · [Citation](entries/R123/CITATION.cff)

### [CC-01-R124 · The length spectrum for one stabilizer space](entries/R124/README.md)

For rank r≥3 put b<sub>r</sub>=ceil((2<sup>r</sup>-1)/3). A pure stabilizer code detecting every single-site Pauli and maximal against arbitrary complex extensions is proposed to exist exactly at n=b<sub>r</sub> or n≥b<sub>r</sub>+2.

The ranks-three and four computations are finite tests. This is a distance-two detection problem. Along b<sub>r</sub> and b<sub>r</sub>+1 the ratio to the unrestricted minimum has lower and upper limits two and four respectively, using the asymptotic value of the unrestricted minimum.

[Full paper](entries/R124/R124.pdf) · [Proof](entries/R124/R124.pdf#page=2) · [Scope](entries/R124/REVIEW.md) · [Sources](entries/R124/REFERENCES.md) · [Reproduction](entries/R124/REPRODUCE.md) · [Citation](entries/R124/CITATION.cff)
