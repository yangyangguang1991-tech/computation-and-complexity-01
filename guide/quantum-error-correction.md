# Quantum error correction

[Volume](../README.md) · [Catalog](../CATALOG.md) · [PDF guide](../Guide.pdf)

### [CC-01-R100 · Maximal dimensions with many computational basis vectors](../entries/R100/README.md)

For n=2<sup>t</sup>≥32 there are n-1 physical qubits. Let A=2<sup>n-1</sup>/n. A maximal single-X-error correcting subspace containing at least A-n+2 computational basis states can have dimension A or any integer from A-n+2 through A-n/2+2.

Containing the specified number of basis states is stronger than a dimension lower bound. Maximality tests all complex extensions. Correction of all single-site Paulis is outside this statement.

[Full paper](../entries/R100/R100.pdf) · [Proof](../entries/R100/R100.pdf#page=2) · [Scope](../entries/R100/REVIEW.md) · [Sources](../entries/R100/REFERENCES.md) · [Reproduction](../entries/R100/REPRODUCE.md) · [Citation](../entries/R100/CITATION.cff)

### [CC-01-R101 · One dimension short and still unextendible](../entries/R101/README.md)

For p=2<sup>t</sup>-1≥15 and A=2<sup>p</sup>/(p+1), a phase conflict yields an inclusion-maximal single-flip code of dimension A-1.

For the specified affine block class the lower endpoint is 4 times 2<sup>p</sup>/(p+1)<sup>2</sup>, equal to 512 at p=15.

[Full paper](../entries/R101/R101.pdf) · [Proof](../entries/R101/R101.pdf#page=2) · [Scope](../entries/R101/REVIEW.md) · [Sources](../entries/R101/REFERENCES.md) · [Reproduction](../entries/R101/REPRODUCE.md) · [Citation](../entries/R101/CITATION.cff)

### [CC-01-R102 · The full spectrum for single bit flips](../entries/R102/README.md)

At p=2<sup>t</sup>-1 with t≥4, every integer from one through 2<sup>p</sup>/(p+1) is proposed as a complex dimension of a maximal code correcting one X error. This gives 1 through 2,048 for p=15.

Away from Hamming lengths only bounds are given. The endpoint check is separate from verifying every interior construction.

[Full paper](../entries/R102/R102.pdf) · [Proof](../entries/R102/R102.pdf#page=2) · [Scope](../entries/R102/REVIEW.md) · [Sources](../entries/R102/REFERENCES.md) · [Reproduction](../entries/R102/REPRODUCE.md) · [Citation](../entries/R102/CITATION.cff)

### [CC-01-R103 · The sharp fourth moment of a two-local Pauli sum](../entries/R103/README.md)

Let p≥3, n=p+1 and H be a nonzero traceless real combination of one- and two-site Pauli terms. For normalized trace τ the stated upper bound on τ(H<sup>4</sup>)/τ(H<sup>2</sup>)<sup>2</sup> is (15n<sup>2</sup>-63n+68)/(n(n-1)).

The identity coefficient is excluded. The diagonal example gives sharpness. Controlling noncommuting terms and identifying every equality case require the coefficient-compression proof.

[Full paper](../entries/R103/R103.pdf) · [Proof](../entries/R103/R103.pdf#page=3) · [Scope](../entries/R103/REVIEW.md) · [Sources](../entries/R103/REFERENCES.md) · [Reproduction](../entries/R103/REPRODUCE.md) · [Citation](../entries/R103/CITATION.cff)

### [CC-01-R104 · Small maximal pure codes correcting one or two errors](../entries/R104/README.md)

For t=1,2 and sufficiently large physical length p, the claimed smallest maximal pure dimension is Θ(2<sup>p</sup>/p<sup>2t</sup>) for bit flips and for all Pauli errors.

The example has dimension 2<sup>290</sup>. Optimal leading constants for maximal pure codes remain open. If degeneracy and dimension one are allowed, the minimum maximal dimension is one.

[Full paper](../entries/R104/R104.pdf) · [Proof](../entries/R104/R104.pdf#page=3) · [Scope](../entries/R104/REVIEW.md) · [Sources](../entries/R104/REFERENCES.md) · [Reproduction](../entries/R104/REPRODUCE.md) · [Citation](../entries/R104/CITATION.cff)

### [CC-01-R105 · A gain from extensions outside the stabilizer class](../entries/R105/README.md)

For correction of one error at an arbitrary position, two codes on 172 physical and 158 logical qubits have stabilizer extension limit 2K. The complex extension optima are 5K/2 and 3K for initial dimension K.

The matrix audit and the analytical cross-operator upper bounds are distinct. The comparison retains the original code. It does not optimize all codes at the given length.

[Full paper](../entries/R105/R105.pdf) · [Proof](../entries/R105/R105.pdf#page=2) · [Scope](../entries/R105/REVIEW.md) · [Sources](../entries/R105/REFERENCES.md) · [Reproduction](../entries/R105/REPRODUCE.md) · [Citation](../entries/R105/CITATION.cff)

### [CC-01-R109 · Exactly five missing syndromes at fixed length](../entries/R109/README.md)

Let m≥11 and N=2<sup>m-1</sup>. For N physical qubits and detection through weight six, the claimed maximum number of nonzero m-subspace targets hit by one or two errors is N-5.

At m=11 the shortest binary translation construction reaching the same count uses 2,037 positions. This length is specific to the binary comparison. Matrix replay gives the lower witness.

[Full paper](../entries/R109/R109.pdf) · [Proof](../entries/R109/R109.pdf#page=2) · [Scope](../entries/R109/REVIEW.md) · [Sources](../entries/R109/REFERENCES.md) · [Reproduction](../entries/R109/REPRODUCE.md) · [Citation](../entries/R109/CITATION.cff)

### [CC-01-R110 · Coherent extensions retaining a fixed initial code](../entries/R110/README.md)

Minimize the increment among inclusion-maximal correcting extensions containing the initial code. With high probability in the near-covering model, for realized h≥2 and short-error occupancy λ, the coherent increment has order Θ(K/(h λ)). Separate syndrome additions cost Θ(K/λ). Preserving linear or stabilizer structure costs K.

The branches h=0 and h=1 are separate. The reported 4,096 is achievable. It is not certified as the exact minimum. Testing the saved witness and searching for it have different costs.

[Full paper](../entries/R110/R110.pdf) · [Proof](../entries/R110/R110.pdf#page=3) · [Scope](../entries/R110/REVIEW.md) · [Sources](../entries/R110/REFERENCES.md) · [Reproduction](../entries/R110/REPRODUCE.md) · [Citation](../entries/R110/CITATION.cff)

### [CC-01-R111 · Removing the logarithm for sparse random initial codes](../entries/R111/README.md)

Fix 1≤s≤7 and δ>0. Let D count nonzero short errors and (1+δ) log₂ D≤a≤n. With high probability the minimum total size among inclusion-maximal correcting extensions retaining the random initial code is Θ(2<sup>n</sup>/D), with purity required in the quantum model.

The comparison with deletion alone, of order 2<sup>n</sup> ln n/D, additionally assumes a≤n<sup>1-ε</sup> for fixed ε>0. The objective is total size among maximal extensions. Commutation conditioning requires a local avoidance argument.

[Full paper](../entries/R111/R111.pdf) · [Proof](../entries/R111/R111.pdf#page=2) · [Scope](../entries/R111/REVIEW.md) · [Sources](../entries/R111/REFERENCES.md) · [Reproduction](../entries/R111/REPRODUCE.md) · [Citation](../entries/R111/CITATION.cff)

### [CC-01-R112 · Small maximal distance-six through distance-eight codes](../entries/R112/README.md)

For each fixed s in {5,6,7}, the minimum size among maximal codes, with purity in the quantum model, is Θ(2<sup>n</sup>/n<sup>s</sup>) for every sufficiently large n. The constructions have distance s+1 and syndrome radius s.

The experiment tests only the seed. The construction also requires a completion step, a derandomization argument and, for the stabilizer variant, simultaneous commutation. No practical length threshold, sharp constant or extension to s≥8 is certified.

[Full paper](../entries/R112/R112.pdf) · [Proof](../entries/R112/R112.pdf#page=3) · [Scope](../entries/R112/REVIEW.md) · [Sources](../entries/R112/REFERENCES.md) · [Reproduction](../entries/R112/REPRODUCE.md) · [Citation](../entries/R112/CITATION.cff)

### [CC-01-R122 · Maximal pure detecting codes need not span](../entries/R122/README.md)

A 27-qubit pure detecting code has dimension 2<sup>20</sup> and error span fraction 75/128 yet permits no strict complex extension. Separately the proposed minimum dimension is (1/2+O(n<sup>-1/3</sup>)) 2<sup>n</sup>/(1+nu n), for nu=1 or 3.

Maximality is by inclusion. The model detects a single X or all single Paulis, according to nu. It is distinct from arbitrary single-error correction. The finite witness does not prove the asymptotic constant or give a general efficient encoder.

[Full paper](../entries/R122/R122.pdf) · [Proof](../entries/R122/R122.pdf#page=3) · [Scope](../entries/R122/REVIEW.md) · [Sources](../entries/R122/REFERENCES.md) · [Reproduction](../entries/R122/REPRODUCE.md) · [Citation](../entries/R122/CITATION.cff)

### [CC-01-R123 · The asymptotic cost of a fixed stabilizer basis](../entries/R123/README.md)

In the pure codeword-stabilized class, maximality forces coverage by the code and single-error images. The proposed ratio of the two minimum maximal dimensions, restricted over unrestricted, tends to two.

The restricted and unrestricted minima are optimized separately at each length. The comparison requires the asymptotic lower and upper bounds for unrestricted pure codes, with leading constant one half. Individual codes need not have this ratio.

[Full paper](../entries/R123/R123.pdf) · [Proof](../entries/R123/R123.pdf#page=3) · [Scope](../entries/R123/REVIEW.md) · [Sources](../entries/R123/REFERENCES.md) · [Reproduction](../entries/R123/REPRODUCE.md) · [Citation](../entries/R123/CITATION.cff)

### [CC-01-R124 · The length spectrum for one stabilizer space](../entries/R124/README.md)

For rank r≥3 put b<sub>r</sub>=ceil((2<sup>r</sup>-1)/3). A pure stabilizer code detecting every single-site Pauli and maximal against arbitrary complex extensions is proposed to exist exactly at n=b<sub>r</sub> or n≥b<sub>r</sub>+2.

The ranks-three and four computations are finite tests. This is a distance-two detection problem. Along b<sub>r</sub> and b<sub>r</sub>+1 the ratio to the unrestricted minimum has lower and upper limits two and four respectively, using the asymptotic value of the unrestricted minimum.

[Full paper](../entries/R124/R124.pdf) · [Proof](../entries/R124/R124.pdf#page=2) · [Scope](../entries/R124/REVIEW.md) · [Sources](../entries/R124/REFERENCES.md) · [Reproduction](../entries/R124/REPRODUCE.md) · [Citation](../entries/R124/CITATION.cff)
