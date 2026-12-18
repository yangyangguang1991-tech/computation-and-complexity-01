# Distributed computation

[Volume](../README.md) · [Catalog](../CATALOG.md) · [PDF guide](../Guide.pdf)

### [CC-01-R027 · Linear hashing and balanced simulation](../entries/R027/README.md)

For q=2<sup>B</sup>>1 nodes and the full quadratic Majorana sector with even m, exact balance requires and suffices that m be a square and q divide its square root. Transverse-field Ising potential exchange reduces to a cut.

A single node is trivial. The premise uses the full independent generator set. A fixed parity sector needs a separate count. Cross-color tree gates, coupled terms and measured byte traffic are distinct metrics.

[Full paper](../entries/R027/R027.pdf) · [Proof](../entries/R027/R027.pdf#page=3) · [Scope](../entries/R027/REVIEW.md) · [Sources](../entries/R027/REFERENCES.md) · [Reproduction](../entries/R027/REPRODUCE.md) · [Citation](../entries/R027/CITATION.cff)

### [CC-01-R028 · Whole-row erasures and commutation tables](../entries/R028/README.md)

Surviving λ-1 row losses requires each ordered axis pair at least λ times. For two internally commuting lists the minimum physical qubit count for a cross-commutation table A is its binary rank.

The square test is necessary. General capacity remains open. Repeated labels and zero-qubit identity are allowed. An all-ones table has rank one and constant communication cost zero. Deterministic communication upper bounds are separate.

[Full paper](../entries/R028/R028.pdf) · [Proof](../entries/R028/R028.pdf#page=3) · [Scope](../entries/R028/REVIEW.md) · [Sources](../entries/R028/REFERENCES.md) · [Reproduction](../entries/R028/REPRODUCE.md) · [Citation](../entries/R028/CITATION.cff)

### [CC-01-R069 · Certification, equality and tomography with hybrid messages](../entries/R069/README.md)

Let kq≥2, Q=min(q,D), K=min(kQ<sup>2</sup>,DQ) and allow R public seeds. Certification and equality of two equal-size groups have proposed order D<sup>2</sup> max(1,D/√(KR))/(√(K) ε<sup>2</sup>). Tomography has order D<sup>4</sup>/(K ε<sup>2</sup>).

The converses here use ε≤1/16384. There is no feedback or preshared entanglement. Certification against a known reference and equality of two unknown states use different experiments.

[Full paper](../entries/R069/R069.pdf) · [Proof](../entries/R069/R069.pdf#page=2) · [Scope](../entries/R069/REVIEW.md) · [Sources](../entries/R069/REFERENCES.md) · [Reproduction](../entries/R069/REPRODUCE.md) · [Citation](../entries/R069/CITATION.cff)

### [CC-01-R071 · Distributed overlap and purity estimation](../entries/R071/README.md)

Write K<sub>e</sub>=min(D<sup>2</sup>,k q<sup>2</sup>,D q e). With sufficient public randomness the proposed sample order for both tasks is max(ε<sup>-2</sup>, D/(K<sub>e</sub> ε<sup>2</sup>), D/(√(K<sub>e</sub>) ε)). Use independent sender–referee links and 0<ε≤1/1024.

Exclude k=q=1. The lower bound must handle distinct compression channels and the prescribed link independence. A multipartite preshared state or feedback would change the model.

[Full paper](../entries/R071/R071.pdf) · [Proof](../entries/R071/R071.pdf#page=2) · [Scope](../entries/R071/REVIEW.md) · [Sources](../entries/R071/REFERENCES.md) · [Reproduction](../entries/R071/REPRODUCE.md) · [Citation](../entries/R071/CITATION.cff)

### [CC-01-R072 · Heterogeneous resources and high-confidence tomography](../entries/R072/README.md)

Without assistance the common-list certification quantity W sums pairwise products of the smaller U and smaller V. With independent star links the tomography resource sum S has threshold D<sup>2</sup>(D<sup>2</sup>+ln(1/δ))/ε<sup>2</sup>.

These are three statements with different assistance assumptions. The confidence tail requires a direct probability argument. An expectation bound alone cannot deliver it.

[Full paper](../entries/R072/R072.pdf) · [Proof](../entries/R072/R072.pdf#page=2) · [Scope](../entries/R072/REVIEW.md) · [Sources](../entries/R072/REFERENCES.md) · [Reproduction](../entries/R072/REPRODUCE.md) · [Citation](../entries/R072/CITATION.cff)

### [CC-01-R074 · One full-sample side and private randomness](../entries/R074/README.md)

With n homogeneous compressed copies on one side and m full samples on the other, unknown-state equality additionally needs nm of order at least D<sup>4</sup>/(K ε<sup>4</sup>). Each one-sided threshold still applies. Use independent star links, kq≥2 and full trace norm error 0<ε≤1/16384.

Fixed bounded error, simultaneous one-way messages and no feedback. Independent links are allowed only in the corresponding assisted model. Correlations for the necessity argument need separate verification.

[Full paper](../entries/R074/R074.pdf) · [Proof](../entries/R074/R074.pdf#page=2) · [Scope](../entries/R074/REVIEW.md) · [Sources](../entries/R074/REFERENCES.md) · [Reproduction](../entries/R074/REPRODUCE.md) · [Citation](../entries/R074/CITATION.cff)

### [CC-01-R075 · Finite public seeds and dictionaries for overlap estimation](../entries/R075/README.md)

For fixed small error, 2 ≤ k ≤ D classical labels and a uniform public seed with R values, the bounds agree in order when k<sup>4</sup> R ≤ D<sup>3</sup> or R ≥ √(k). The best admissible low-overlap dictionary achieves order D/log D.

A lower bound for every admissible dictionary and an upper bound for a suitably designed dictionary have different quantifiers. The intermediate regime remains open.

[Full paper](../entries/R075/R075.pdf) · [Proof](../entries/R075/R075.pdf#page=3) · [Scope](../entries/R075/REVIEW.md) · [Sources](../entries/R075/REFERENCES.md) · [Reproduction](../entries/R075/REPRODUCE.md) · [Citation](../entries/R075/CITATION.cff)

### [CC-01-R079 · Equality testing with two homogeneous budgets](../entries/R079/README.md)

Assume each side permits a nonconstant output. On each side set U=min(q,D), V=min(kq,D), K=UV. Take W=min(U<sub>a</sub>,U<sub>b</sub>) min(V<sub>a</sub>,V<sub>b</sub>). The proposed threshold requires n<sup>2</sup> K<sub>a</sub>, m<sup>2</sup> K<sub>b</sub> and nmW all of order at least D<sup>4</sup>/ε<sup>4</sup>.

Each side is internally homogeneous. The model uses simultaneous one-way messages without preshared entanglement. The conclusion is restricted to homogeneous pairs.

[Full paper](../entries/R079/R079.pdf) · [Proof](../entries/R079/R079.pdf#page=2) · [Scope](../entries/R079/REVIEW.md) · [Sources](../entries/R079/REFERENCES.md) · [Reproduction](../entries/R079/REPRODUCE.md) · [Citation](../entries/R079/CITATION.cff)

### [CC-01-R081 · Equality testing for two heterogeneous budget lists](../entries/R081/README.md)

Three large aggregate budgets and the naive cuts alone need not suffice. We give restricted criteria when all cross-list pairs are coordinatewise comparable or all are crossed.

The matching necessity uses ε≤c0/√(D) along with the uniform small-error assumption. Comparable-list necessity has an additive D<sup>6</sup> term. These are not matching bounds for arbitrary mixed lists or all fixed gaps.

[Full paper](../entries/R081/R081.pdf) · [Proof](../entries/R081/R081.pdf#page=2) · [Scope](../entries/R081/REVIEW.md) · [Sources](../entries/R081/REFERENCES.md) · [Reproduction](../entries/R081/REPRODUCE.md) · [Citation](../entries/R081/CITATION.cff)
