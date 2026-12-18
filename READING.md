# Computation and Complexity, Volume I · Reading list

[Contents](README.md) · [Full catalog](CATALOG.md) · [PDF guide](Guide.pdf)

Each identifier opens the complete paper. The linked title opens its sources and local verification instructions. The statements below retain the assumptions of the entry abstracts.

## Classical graph algorithms

**[R000](entries/R000/R000.pdf)** · [Distinguishing arc colorings of complete symmetric digraphs](entries/R000/README.md)

Conjecture 11 fails at eight vertices under its unrestricted reading. Under the special orders of Proposition 10 the stated equality holds.

**[R002](entries/R002/R002.pdf)** · [Static greedy sampling on cographs and a four-vertex path](entries/R002/README.md)

Fairfax-Ball already gives uniform sampling on cographs by positive exponential rates. We consider activities, equal rates, substitution of modules and arbitrary positive laws on P4.

**[R004](entries/R004/R004.pdf)** · [The five-vertex path revisited](entries/R004/README.md)

We reproduce Fairfax-Ball’s result for the five-vertex path. Uniform output is in the closure, and no finite strictly positive rate vector attains it. The classification through order four is also prior work.

**[R006](entries/R006/R006.pdf)** · [Greedy laws on cycles, paths and trees with attached leaves](entries/R006/README.md)

Uniformity fails even in the closure of the output laws on every cycle of length 3k with integer k ≥ 2. We also treat paths, trees of radius at most two and positive activities on trees with a private leaf at every vertex.

**[R017](entries/R017/R017.pdf)** · [Lift ranks and extended formulations for stretched cliques](entries/R017/README.md)

Starting from FRAC, for d≥0 and s,t≥1 both linear ranks are d+s+t-2. The proposed semidefinite rank is d when s=t=1 and d+1 otherwise. The formulation has linear size.

**[R025](entries/R025/R025.pdf)** · [Uniform families with a prescribed number of disjoint pairs](entries/R025/README.md)

Each member of a d-uniform family has at most one disjoint partner. For n≥2d put N=C(2d-1,d) and h=n-2d. If N-m has binomial expansion sum C(a<sub>j</sub>,j), the proposed maximum with m pairs is 2m + sum C(h+a<sub>j</sub>,a<sub>j</sub>-j).

## Measurements and circuits

**[R001](entries/R001/R001.pdf)** · [Worst coordinate variance with noisy readout](entries/R001/README.md)

On N independent copies, conditional on the setting, readout noise has a known law independent of the state, ideal outcome and history. For positive information value τ the minimax weighted variance under global unbiasedness is 1/(Nτ). At τ=0 global unbiasedness is impossible. Repeating one fixed product distribution costs 3/N in the example, versus 5/(2N) for general designs.

**[R005](entries/R005/R005.pdf)** · [CNOT costs of score-optimal shadow circuits](entries/R005/README.md)

For three qubits the all-to-all and path minima are 4 and 5. For four they are 6 and 7. The specified two-axis class on a path costs 8.

**[R008](entries/R008/R008.pdf)** · [Spreading two Pauli generators on a tree](entries/R008/README.md)

Local Cliffords are free, wires are fixed, there are no ancillas and other generator images are free. For odd n the tree cost is 2(n-1) and the complete-graph cost is 3(n-1)/2. Even n is impossible.

**[R009](entries/R009/R009.pdf)** · [Local stability of a Clifford shadow optimum](entries/R009/README.md)

For n=1 the score is constant. For n=3 or n≥5 the extremum is strict modulo local orbits. At n=2 and 4 extra flat axes coexist with non-strict optimality.

**[R010](entries/R010/R010.pdf)** · [Simultaneous replacement of arbitrary Pauli rotations](entries/R010/README.md)

Three arbitrary-angle rotations always permit one Clifford probability law for all squared Pauli transfers. Four may fail on two or more qubits. Weights are nonnegative and sum to one.

**[R011](entries/R011/R011.pdf)** · [An exact four-T compiler and a five-T obstruction](entries/R011/README.md)

On a fixed register one distribution matches all squared Pauli transfer entries through four T gates. Five can fail for n≥2. At n≥4 the worst support size at the positive threshold is 16.

**[R076](entries/R076/R076.pdf)** · [Corner derivatives of a black-box quantum measurement](entries/R076/README.md)

For fixed mixed derivative order J, T≥J copies per call, absolute error ε T<sup>J</sup> and failure probability α, the proposed expected call cost is Θ(ε<sup>-2</sup> ln(1/α) min(T,ln(1/ε))<sup>2J</sup>). Assume 0<α≤1/4 and sufficiently small normalized ε.

**[R114](entries/R114/R114.pdf)** · [Random Pauli shadows and a three-qubit counterexample](entries/R114/README.md)

For a universal all-state unbiased matrix report from a separable one-copy measurement, random Pauli sampling minimizes the worst variance over norm-one Hermitian tests. The value equals 3<sup>k</sup> through k=2 and exceeds it for k≥3.

**[R115](entries/R115/R115.pdf)** · [Variance growth for product and separable inputs](entries/R115/README.md)

For pure product and fully separable inputs the proposed kth root limit for both variance and second moment is C=a+9/(4a), a=(11-√(13))/4, approximately 3.065741454.

**[R116](entries/R116/R116.pdf)** · [A variational formula at fixed entanglement depth](entries/R116/README.md)

For fixed b the common variance and second-moment base C<sub>b</sub> is the maximum over block sizes j≤b and pure j-qubit states of Gamma(T<sub>j</sub>)<sup>1/j</sup>. The unrestricted base is the supremum over b.

**[R117](entries/R117/R117.pdf)** · [Strict growth with weak input entanglement](entries/R117/README.md)

The rational certificates support C₁<C₂<C₄. The first two bases are about 3.065741454089 and 3.065838447446. A four-qubit witness gives C₄>3.065838447450.

**[R118](entries/R118/R118.pdf)** · [Uniform bounds under a pair budget](entries/R118/README.md)

For at most r disjoint pairs per pure component and k-2r remaining sites at full budget, worst variance and second moment have proposed order C₁<sup>k-2r</sup> C₂<sup>2r</sup>/√(1+r).

**[R119](entries/R119/R119.pdf)** · [Three-qubit separation and unrestricted bounds](entries/R119/README.md)

The bounds are C₁<C₂<C₃ and 3.0659938<C∞<3.1897693274. The three-qubit example alone exceeds the certified upper endpoint of C₂.

**[R120](entries/R120/R120.pdf)** · [Independent permutation groups and the variance exponent](entries/R120/README.md)

Fix b and allow up to b-1 exceptional sites. If the remaining blocks form g=o(k) independently permutation-symmetric groups, the proposed worst-risk base stays C<sub>b</sub> even with intergroup entanglement.

## Channel discrimination

**[R003](entries/R003/R003.pdf)** · [One noisy ancillary qubit in channel discrimination](entries/R003/README.md)

The gain is the supremum over distinct unital qubit channel pairs of the ratio of assisted to unassisted one-shot bias at equal priors. For depolarizing visibility v it is max(1,3v/2).

**[R007](entries/R007/R007.pdf)** · [When amplitude damping improves discrimination](entries/R007/README.md)

With survival q and axial displacement t, 0 ≤ q ≤ 1 and abs(t) ≤ 1-q. Some pair of unital channels benefits at zero temperature exactly for q>2/5.

## Pauli graphs and coloring

**[R012](entries/R012/R012.pdf)** · [A failed strict inclusion of graph counting exponents](entries/R012/README.md)

Using base-two logarithms divided by C(n,2), perfect and h-perfect labelled graphs both have exponent 1/2. This addresses one strict step of equation (16) in Xu et al., version 1.

**[R013](entries/R013/R013.pdf)** · [The quantum graph speed and three colors](entries/R013/README.md)

The normalized exponent for quantum h-bar-perfect graphs is either 1/2 or 2/3. The latter is equivalent to including every three-colorable graph, equivalently every member F<sub>N</sub> of the three-basis family for all N.

**[R014](entries/R014/R014.pdf)** · [Odd subdivisions and a sharp weighted increment](entries/R014/README.md)

Replacing an edge by a path of three edges adds one to the unweighted independence number and at most one to the quantum bound. Iteration gives odd path lengths.

**[R015](entries/R015/R015.pdf)** · [Weighted Pauli bounds on subdivisions of K4](entries/R015/README.md)

For all positive integral edge lengths and nonnegative vertex weights the squared-expectation bound equals the weighted independence number. With length three on every edge the uniform marginal is 7/16.

**[R016](entries/R016/R016.pdf)** · [Stretching vertices and integer certificates for ordered words](entries/R016/README.md)

For center cost a, original weight t, wing weights b<sub>i</sub> and sum S, the sharp increment is max(a,S-min(t,b<sub>1</sub>,...,b<sub>d</sub>)). Ordered stretches with core positions and clique expansions have weighted equality.

**[R018](entries/R018/R018.pdf)** · [Finite powers recovering the weighted independence number](entries/R018/README.md)

For each finite nonempty graph a single even exponent suffices simultaneously for all nonnegative weights. Four suffices for four-colorable graphs.

**[R019](entries/R019/R019.pdf)** · [Fractional coloring for powers of a four-qubit state](entries/R019/README.md)

For tensor powers of the encoded plus state at absolute expectation threshold t, the supremum over copy counts is the maximum of (36/7)<sup>h</sup> 9<sup>l</sup> over nonnegative integers with (√(2)/3)<sup>h</sup> (1/3)<sup>l</sup> ≥ t. The exponent is log(36/7)/log(3/√(2)).

**[R020](entries/R020/R020.pdf)** · [Qubit cost of lexicographic amplification](entries/R020/README.md)

The specified amplification of the complement of the seven-cycle uses the minimum number of qubits for its exact Pauli anticommutation graph.

**[R021](entries/R021/R021.pdf)** · [A tensor-power criterion for each fixed state](entries/R021/README.md)

For a fixed finite state ρ and k > 0, a bound C t<sup>−k</sup> on the fractional chromatic number at every positive threshold t and every tensor power is equivalent to membership of the one-copy vector of powered absolute Pauli expectations in STAB. If the bound holds, one may take C = 1.

**[R022](entries/R022/R022.pdf)** · [An integer supremum missed at every finite copy count](entries/R022/README.md)

For amplitudes (12,5)/13 and threshold 120 times 119 divided by 169<sup>2</sup>, set m=floor(L/2). The fractional chromatic number is 4(2m+1)/(2m+2), strictly below four for every finite L.

## Readout and schedules

**[R023](entries/R023/R023.pdf)** · [Two-axis capacity and concentration of Bell pairs](entries/R023/README.md)

Family A requests X and Z on each site and XX, XZ and ZX on each pair. Family S adds all ZZ requests. For at least three sites this costs exactly one additional setting in the hardware model.

**[R024](entries/R024/R024.pdf)** · [When an extra matching slot helps](entries/R024/README.md)

The relevant quantity is the running maximum of b minus the lower-shadow size of the first b sets in colex order. Only a new record increases capacity.

**[R026](entries/R026/R026.pdf)** · [Three-axis readout with Bell measurements](entries/R026/README.md)

A graph with 45 vertices and 189 edges takes nine direct settings while its coloring template takes eleven. The decision problem is linear-time through eight settings and NP-complete at nine even on complete hardware.

**[R029](entries/R029/R029.pdf)** · [Smallest order beating a coloring template](entries/R029/README.md)

For local product Pauli settings the first possible strict advantage is at eleven vertices. The supplied 26-edge example uses ten rows against eleven.

**[R030](entries/R030/R030.pdf)** · [Settings on powers of cycles](entries/R030/README.md)

We give the setting numbers for third, fourth and fifth neighbors. For fourth neighbors and n≥10 the answer is eleven if 5 divides n and twelve otherwise.

**[R031](entries/R031/R031.pdf)** · [Balanced stabilizer-basis coverings](entries/R031/README.md)

If every commuting subgroup of rank n-1 occurs equally often, the proposed least positive multiplicities for n=2,3,4 and n≥5 are 1,2,2,3. There are 378 labelled optimal schedules on three qubits.

**[R032](entries/R032/R032.pdf)** · [Sharp endpoints for random coverage](entries/R032/README.md)

Take m distinct r-site supports with independent uniform q-ary settings across sites and trials. For fixed q,r and m tending to infinity, the endpoint constants multiplying ln m are q<sup>r-1</sup>/(-ln(1-1/q)) and 1/(-ln(1-q<sup>-r</sup>)).

**[R033](entries/R033/R033.pdf)** · [First-order thresholds on explicit interaction graphs](entries/R033/README.md)

With fixed alphabet, locality and a uniform probability floor η, combine duplicate support-word requests at their largest quota. An explicit support list determines a first-order completion threshold.

**[R034](entries/R034/R034.pdf)** · [Completion-time fluctuations with and without a common core](entries/R034/README.md)

Suppose k<sub>min</sub> ≥ c n₀ for a fixed c>0. With independent identically distributed rows, two fixed interior quantiles of the completion time differ by O(√n₀). Here n₀ is the first n at which the expected minimum normalized count reaches one.

**[R035](entries/R035/R035.pdf)** · [How much independence preserves coverage](entries/R035/README.md)

With q, maximum support size R and probability floor η fixed, 2R-wise independence per row preserves the universal first-order threshold on diverging scales. In general 2R-1 does not suffice.

**[R036](entries/R036/R036.pdf)** · [Trajectory matching and a common refresh clock](entries/R036/README.md)

Positive stationary site kernels with a common lower bound admit a trajectory-based threshold under matching of full trajectories on unions of two supports. A shared refresh process separates update counts from physical time.

**[R037](entries/R037/R037.pdf)** · [Foresight on star measurement schedules](entries/R037/README.md)

The offline adjacent-integer concentration claim assumes k≤C ln m, where m is the number of leaves. The online optimal distribution is a convolution of hitting times without this restriction.

**[R038](entries/R038/R038.pdf)** · [A shared one-step transition kernel](entries/R038/README.md)

For the common doubly stochastic three-axis kernel the optimum avoidance radius is bracketed by 0.87753559 and 0.87753560. Approximate stay, forward and reverse probabilities are 0.188702, 0.641346 and 0.169952.

**[R039](entries/R039/R039.pdf)** · [Site-dependent kernels, coloring and odd cycles](entries/R039/README.md)

The best single-edge avoidance factor is the cube root of 5/8. A deterministic three-cycle at one endpoint and a fair mixture of two cyclic moves at the other attain it.

**[R040](entries/R040/R040.pdf)** · [Short horizons and two-step memory](entries/R040/README.md)

With one-step memory the four-row minimax single-word miss probability is 193/336. With two-step memory the guaranteed completion times are 0 for no edges, 15 for nonempty bipartite graphs and 30 at chromatic number three. At four or more colors there is no finite uniform guarantee.

## Distributed computation

**[R027](entries/R027/R027.pdf)** · [Linear hashing and balanced simulation](entries/R027/README.md)

For q=2<sup>B</sup>>1 nodes and the full quadratic Majorana sector with even m, exact balance requires and suffices that m be a square and q divide its square root. Transverse-field Ising potential exchange reduces to a cut.

**[R028](entries/R028/R028.pdf)** · [Whole-row erasures and commutation tables](entries/R028/README.md)

Surviving λ-1 row losses requires each ordered axis pair at least λ times. For two internally commuting lists the minimum physical qubit count for a cross-commutation table A is its binary rank.

**[R069](entries/R069/R069.pdf)** · [Certification, equality and tomography with hybrid messages](entries/R069/README.md)

Let kq≥2, Q=min(q,D), K=min(kQ<sup>2</sup>,DQ) and allow R public seeds. Certification and equality of two equal-size groups have proposed order D<sup>2</sup> max(1,D/√(KR))/(√(K) ε<sup>2</sup>). Tomography has order D<sup>4</sup>/(K ε<sup>2</sup>).

**[R071](entries/R071/R071.pdf)** · [Distributed overlap and purity estimation](entries/R071/README.md)

Write K<sub>e</sub>=min(D<sup>2</sup>,k q<sup>2</sup>,D q e). With sufficient public randomness the proposed sample order for both tasks is max(ε<sup>-2</sup>, D/(K<sub>e</sub> ε<sup>2</sup>), D/(√(K<sub>e</sub>) ε)). Use independent sender–referee links and 0<ε≤1/1024.

**[R072](entries/R072/R072.pdf)** · [Heterogeneous resources and high-confidence tomography](entries/R072/README.md)

Without assistance the common-list certification quantity W sums pairwise products of the smaller U and smaller V. With independent star links the tomography resource sum S has threshold D<sup>2</sup>(D<sup>2</sup>+ln(1/δ))/ε<sup>2</sup>.

**[R074](entries/R074/R074.pdf)** · [One full-sample side and private randomness](entries/R074/README.md)

With n homogeneous compressed copies on one side and m full samples on the other, unknown-state equality additionally needs nm of order at least D<sup>4</sup>/(K ε<sup>4</sup>). Each one-sided threshold still applies. Use independent star links, kq≥2 and full trace norm error 0<ε≤1/16384.

**[R075](entries/R075/R075.pdf)** · [Finite public seeds and dictionaries for overlap estimation](entries/R075/README.md)

For fixed small error, 2 ≤ k ≤ D classical labels and a uniform public seed with R values, the bounds agree in order when k<sup>4</sup> R ≤ D<sup>3</sup> or R ≥ √(k). The best admissible low-overlap dictionary achieves order D/log D.

**[R079](entries/R079/R079.pdf)** · [Equality testing with two homogeneous budgets](entries/R079/README.md)

Assume each side permits a nonconstant output. On each side set U=min(q,D), V=min(kq,D), K=UV. Take W=min(U<sub>a</sub>,U<sub>b</sub>) min(V<sub>a</sub>,V<sub>b</sub>). The proposed threshold requires n<sup>2</sup> K<sub>a</sub>, m<sup>2</sup> K<sub>b</sub> and nmW all of order at least D<sup>4</sup>/ε<sup>4</sup>.

**[R081](entries/R081/R081.pdf)** · [Equality testing for two heterogeneous budget lists](entries/R081/README.md)

Three large aggregate budgets and the naive cuts alone need not suffice. We give restricted criteria when all cross-list pairs are coordinatewise comparable or all are crossed.

## Clocks and combinatorics

**[R041](entries/R041/R041.pdf)** · [A graph test for shortest schedules](entries/R041/README.md)

For independent stationary sites on r-uniform requests, a q<sup>r</sup>-row schedule requires and, under the stated model, is realized by an a<sub>p</sub>-fold coloring with at most r a<sub>p</sub> colors for every prime exponent a<sub>p</sub> in q.

**[R042](entries/R042/R042.pdf)** · [Visible memory and circular words](entries/R042/README.md)

For two-site shortest schedules the required uniform history length is three for alphabets 3 and 4, and two for the other q≥2. The odd-alphabet circular-word condition has exceptional pairs (3,2) and (3,3).

**[R043](entries/R043/R043.pdf)** · [Visible memory versus hidden states](entries/R043/README.md)

Four six-setting stations can cover 1,296 rows with three visible symbols of history. The proposed optimal peak and total state counts are 216 and 534. With four symbols they are 162 and 390.

**[R044](entries/R044/R044.pdf)** · [Digit decoding for a fixed period](entries/R044/README.md)

Every exact cover at period N permits complete local digit decoding precisely when the sum over primes of min(2,v<sub>p</sub>(N)) is at most five. The first period admitting failure is 900.

**[R045](entries/R045/R045.pdf)** · [Possible stopping points at fixed site sizes](entries/R045/README.md)

With total period N and station sizes q<sub>i</sub> there exists a tight cover permitting an early stop exactly when some q<sub>i</sub> and N/q<sub>i</sub> each have at least three distinct prime factors.

## Covering and coding

**[R046](entries/R046/R046.pdf)** · [Deterministic coverage up to a weight budget](entries/R046/README.md)

For fixed permitted missing fraction δ, O(3<sup>w</sup>) rows suffice for the required fraction of fully covered supports simultaneously at every j≤w.

**[R047](entries/R047/R047.pdf)** · [Projection coverage and faces of the cube](entries/R047/README.md)

For k≥1, j=n−k≥2 and 2<sup>j</sup> rows, the binary fraction of k-dimensional faces hit is at most 5/6+1/(3(k+1)). We discuss equality in the binary and ternary cases.

**[R048](entries/R048/R048.pdf)** · [Full-weight budgets and a missing-pattern exponent](entries/R048/README.md)

For ternary tables the claimed upper limit of R/O is below 1.26 and the lower limit of O/M exceeds 1.15. R is the expected-target budget for sampling without replacement, O the optimal budget and M the counting relaxation.

**[R049](entries/R049/R049.pdf)** · [A 17-bit counterexample for the binary erasure channel](entries/R049/README.md)

Six equiprobable messages, independent erasures at 3/4 and optimal decoding give error(A) - error(B) = 2959011/34359738368 > 0. This refutes Conjecture 55 in the 2018 journal version.

**[R050](entries/R050/R050.pdf)** · [Odd message counts and erasure-dependent optima](entries/R050/README.md)

For odd M = 2k + 1 ≥ 7 and lengths divisible by the binomial coefficient C(M,k), no binary code is optimal at every erasure probability. A star construction improves on the fair weak flip code at high erasure probabilities.

**[R051](entries/R051/R051.pdf)** · [Critical rank and the cost of reading a linear table](entries/R051/README.md)

For fixed field size q with m and n-m both diverging, the proposed optimal expected excess over seeing m distinct positions is n/(n-m) times the sum of 1/(q<sup>j</sup>-1) over j≥1, up to a vanishing error inside the multiplier.

**[R052](entries/R052/R052.pdf)** · [Extremal four-dimensional codes and ovoids](entries/R052/README.md)

For length q<sup>2</sup>+1, size q<sup>4</sup> and distance q<sup>2</sup>-q, there exist codes inequivalent to every additive code for prime powers q≥5. At q=3 every such code is equivalent to a linear code.

**[R053](entries/R053/R053.pdf)** · [A critical-window loss for one linear block](entries/R053/README.md)

For a fixed prime power q and fixed 0<p<1, let m=np+O(√n) as n tends to infinity. With q<sup>m</sup> rows, the mean coverage of independent uniform rows eventually exceeds the optimum single linear block for q=2,3. The comparison reverses for q≥4.

**[R054](entries/R054/R054.pdf)** · [Rows for vanishing average miss probability](entries/R054/README.md)

For fixed 0 < ω < 3/4, let w = floor(ωn). Under the uniform distribution on Pauli strings of weight at most w, the minimum number of product measurements for mean miss probability at most δ is Θ(3<sup>w</sup> log(1/δ)) when δ tends to zero and δ ≥ n<sup>−C</sup> for a fixed C > 0.

**[R055](entries/R055/R055.pdf)** · [A quaternary 256-row, 17-column exclusion](entries/R055/README.md)

Intersection strictly greater than 128 with the fixed elliptic code forces equality under the stated extremal parameters. One structural branch of the classification is excluded.

**[R097](entries/R097/R097.pdf)** · [Redundant distance congruences and a nonlinear obstruction](entries/R097/README.md)

For integral unordered even-distance counts with the specified total, the designated modulo-eight condition is automatic. At length eight and size thirteen only three of five candidate profiles are realized.

**[R098](entries/R098/R098.pdf)** · [Unique completion at binary Hamming lengths](entries/R098/README.md)

Put n=2<sup>t</sup>, t≥3 and A=2<sup>n-1</sup>/n. A binary distance-at-least-three code of length n-1 missing at most n/2-2 words from A is claimed to have a unique perfect completion.

**[R099](entries/R099/R099.pdf)** · [The three largest maximal binary code sizes](entries/R099/README.md)

For n=2<sup>t</sup>≥32, length n-1 and A=2<sup>n-1</sup>/n, the proposed three largest sizes of inclusion-maximal single-error codes are A, A-n/2+1 and A-n+4.

**[R106](entries/R106/R106.pdf)** · [Finite witnesses for maximal three-error correction](entries/R106/README.md)

The specified binary [45,26,7] and quantum [[28,4,7]] examples have syndrome covering radius six. Radius five misses targets.

**[R107](entries/R107/R107.pdf)** · [Stopping laws under check deletion](entries/R107/README.md)

For fixed order and the specified random starting ensemble, uniform admissible deletion and exhaustive best deletion each have a proposed two-point stopping law on adjacent ranks.

**[R108](entries/R108/R108.pdf)** · [Density transitions for syndrome subspaces](entries/R108/README.md)

Let B=2<sup>m</sup> with m sufficiently large and length free. Detect through s and hit targets with weight at most k. For fixed 3k≤s<4k the stated maximum is B/2+2<sup>w(k-floor(s/4)-1)</sup>-1 with w=1 for flips and w=2 for full Pauli errors.

**[R113](entries/R113/R113.pdf)** · [Completing approximate covers with disjoint representations](entries/R113/README.md)

Fix s,J. Assume constructible seeds at every large m with no short kernel, range Θ(m<sup>s</sup>) and O(m<sup>s-1</sup>) missed points. The proposed completion keeps the order and supplies J disjoint weight-s representations of each nonzero target.

**[R121](entries/R121/R121.pdf)** · [Independent domination in fixed prime-power Hamming graphs](entries/R121/README.md)

For every fixed prime power q and all integer lengths n tending to infinity the proposed independent domination number is asymptotic to q<sup>n</sup>/(1+(q-1)n).

## Quantum tomography

**[R056](entries/R056/R056.pdf)** · [Generic uniqueness under product Pauli settings](entries/R056/README.md)

The setting exponent g(α), with α=log₂(r)/n, equals α up to α=(log2 3)/2. This places the transition at rank 3<sup>n/2</sup> in the generic exact-probability problem.

**[R060](entries/R060/R060.pdf)** · [Sampled tomography of a typical eigenframe](entries/R060/README.md)

For fixed B≥2 and Haar eigenframes with maximum eigenvalue at most B/r and n<sup>-a</sup>≤ε≤1/64 in full trace norm, the proposed leading terms of log2 settings and log₂(copies times ε<sup>2</sup>) are n g(α) and n(1+α+g(α)).

**[R065](entries/R065/R065.pdf)** · [Adaptive single-qubit tomography in the worst case](entries/R065/README.md)

For all n-qubit states, fixed success probability strictly between one half and one and half trace norm error 0<ε≤ε₀<2/(3 π), the proposed copy complexity is Θ(10<sup>n</sup>/ε<sup>2</sup>). Each copy is measured with effects separable across its qubits. Only the classical history passes between copies.

**[R066](entries/R066/R066.pdf)** · [Tomography with a budget of pairs](entries/R066/README.md)

Allow any matching of at most m disjoint pairs per copy, with no graph restriction. The proposed criterion for the order 8<sup>n</sup>/ε<sup>2</sup> is n-2m=O(√(n)). Fixed blocks have a separate product design formula. Use half trace norm and 0<ε≤ε₀<2/(3π).

**[R067](entries/R067/R067.pdf)** · [Measurement design for testing versus tomography](entries/R067/README.md)

The fixed product-Pauli testing coefficient at the maximally mixed state is √(28<sup>n</sup>-1), while the tomography design value is 10<sup>n</sup>-1. Fixed, limited-public-seed and adaptive tests have different converses.

## Nonlocal stabilizer entropy

**[R057](entries/R057/R057.pdf)** · [A fourth moment for one operator and exterior projections](entries/R057/README.md)

For nonnegative spectra with descents only at powers of two or one below them, sorted computational order is proposed to maximize the one-operator fourth moment. A rank b=2<sup>k</sup>-1 projector satisfies F≤b(b<sup>2</sup>-b+1).

**[R058](entries/R058/R058.pdf)** · [A proposed sub-bit approximation for E27](entries/R058/README.md)

For arbitrary bipartite qubit registers and Schmidt spectra the claimed entropy loss of sorted computational pairing is at most log₂(500/251), approximately 0.994241 bits.

**[R059](entries/R059/R059.pdf)** · [Rank-eight and rank-nine Schmidt spectra](entries/R059/README.md)

The proposed sorted-pairing optimum covers ranks eight and nine with at most four qubits per side. Rank nine therefore needs four qubits on both sides. For arbitrary registers the rank-eight statement covers specified spectral families.

**[R073](entries/R073/R073.pdf)** · [Five exceptional amplitudes and a relaxation gap](entries/R073/README.md)

After equalizing register dimensions by padding, sorted Schmidt pairing is proposed to be optimal when at most five amplitudes differ from a common value. Deviations can have either sign or be zero entries.

## Finite fields and tensors

**[R061](entries/R061/R061.pdf)** · [Affine projections and strength-three covering arrays](entries/R061/README.md)

For s,m≥2, in the stated extension-field projection class at least s(m-1)+1 maps are required to preserve every affine basis somewhere. Equality in this class requires and suffices that q≥s(m-1).

**[R062](entries/R062/R062.pdf)** · [Rigidity of shortest multiplication algorithms](entries/R062/README.md)

For s,m≥2 the stated multilinear rank of s-input multiplication in the degree-m extension over F<sub>q</sub> is at least s(m-1)+1. The proposed equality criterion is q≥s(m-1).

**[R063](entries/R063/R063.pdf)** · [A counting obstruction for ordinary binary tensor rank](entries/R063/README.md)

Under ordinary tensor rank over F2, the even and odd formulas in the publisher abstract undercount the maximum for orders n≥15. At n=24 the proposed 354,294 summands can encode at most 13,817,466 bits.

**[R064](entries/R064/R064.pdf)** · [Five- and six-input products over F4](entries/R064/README.md)

The proposed nonsymmetric ranks over F2 are 15 and 24, respectively. These count pure terms of a multilinear map.

**[R068](entries/R068/R068.pdf)** · [Growth of a restricted multiplication recursion](entries/R068/README.md)

Among the specified grouping recursions processing at most six inputs per step, the proposed optimal growth root solves λ<sup>6</sup>=18+3 λ and is about 1.687126.

**[R070](entries/R070/R070.pdf)** · [Seven and eight inputs and the price of symmetry](entries/R070/README.md)

The bounds are 39≤M7≤41 and M8≤69. A required transposition raises the seven-input minimum to 42. The 39-term order-three symmetry is excluded in the prescribed action.

## Optical channels

**[R077](entries/R077/R077.pdf)** · [From coherent probes to energy-constrained inputs](entries/R077/README.md)

In a fixed number of modes let H=ln(1/η), n=max(1,H/ln(e+H/L)). If outputs differ by at most η on coherent probes of brightness at most L, the worst full trace norm discrepancy at energy E has order min(2,η+√(E/n)).

**[R078](entries/R078/R078.pdf)** · [How many brightness levels resolve a photon response](entries/R078/README.md)

For single-mode order J≥1, at most m≤J intensities cannot guarantee arbitrary accuracy. With fixed m>J, fixed peak and fixed risk the proposed query order is ε<sup>-2-2J/(m-J)</sup>.

**[R080](entries/R080/R080.pdf)** · [Number of coherent settings needed for extrapolation](entries/R080/README.md)

Put H = ln(1/η) and n = max(1,H/ln(e+H/L)), where η is the error and L is the brightness cap. With d fixed modes, a list serving every energy budget at a sufficiently large fixed error multiplier requires order n<sup>2d</sup> settings. Fixing positive E and a positive brightness cap in advance gives order n<sup>d</sup> ln n.

**[R082](entries/R082/R082.pdf)** · [Logarithmic cost of optical channel equality](entries/R082/README.md)

Fix finitely many input modes, finite output dimension at least two, energy E>0 and fixed risk 0<α≤1/4. With full trace norm error ε the proposed leading terms of ln T are 16E/ε<sup>2</sup> at unlimited brightness and 32E ln(1/ε)/ε<sup>2</sup> at a fixed positive peak.

**[R083](entries/R083/R083.pdf)** · [Second order for one mode and two photon bands](entries/R083/README.md)

At unrestricted probe brightness, fixed positive E and fixed finite output dimension q≥2, with 0<α≤1/4, put K=16E/ε<sup>2</sup> and A=ln(1/α). The proposed expansion is ln(T/A)=K+rₘᵢₓ √(K)+o(√(K)).

## Local discrimination and communication

**[R084](entries/R084/R084.pdf)** · [Optimal feedback gain at equal priors](entries/R084/README.md)

For a finite equiprobable set of single-copy maximally entangled two-qubit pure states, the proposed maximum additive feedback gain is about 0.00883770, with regular tetrahedral axes achieving equality.

**[R085](entries/R085/R085.pdf)** · [Unequal priors, guesses and geometric constraints](entries/R085/README.md)

Only the m ordinary states share a prior q. The orthogonal exceptional state has prior p, with p+mq=1. Optimizing the priors gives maximum gain about 0.0095945075. Four nonzero decisions after a message may be necessary.

**[R086](entries/R086/R086.pdf)** · [Two limiting behaviors for four-state discrimination](entries/R086/README.md)

In one four-state example every finite-round optimum falls short of S but order log(1/ε) rounds approach it to ε. In a second example even the closure stays strictly below S.

**[R089](entries/R089/R089.pdf)** · [Parallel measurement and the Cohen channel](entries/R089/README.md)

With the prescribed first sender, for the labelled four-output instrument and unlabelled Cohen channel the proposed optimal half diamond error at k copies and m messages is 1-exp(-Θ(k γ<sup>m</sup>)). The respective bases are q and (Q ε)<sup>1/4</sup>.

## Classical protocols

**[R087](entries/R087/R087.pdf)** · [Exact tails for private four-output sampling](entries/R087/README.md)

For independent uniform inputs and symmetric bias a, one geometric protocol optimizes every completion deadline under almost sure completion. Its expected message count is 2+1/(2a).

**[R088](entries/R088/R088.pdf)** · [Parallel deadlines for joint sampling](entries/R088/README.md)

Fix the first speaker and independent input pairs. Require the exact product output law on every input, conditional independence of the public transcript and the inputs given the output vector, and almost sure termination. A coordinate finishes when the public transcript first determines its output. The maximum probability of meeting every deadline and the minimum probability of missing every deadline each factor into the corresponding one-task optima.

**[R090](entries/R090/R090.pdf)** · [A Chernoff exponent for public transcript simulation](entries/R090/README.md)

Fix the first speaker and message count m before taking k to infinity. With the observer seeing both inputs and every message, the optimized interior Chernoff coefficients multiply.

**[R091](entries/R091/R091.pdf)** · [Semi-honest feasibility without shared setup under a fixed worst-case message bound](entries/R091/README.md)

For finite alphabets, symmetric targets, semi-honest parties, private coins and no shared setup, feasibility including equality at the error threshold is Turing decidable for rational or real algebraic input and a given worst-case round cap.

**[R092](entries/R092/R092.pdf)** · [Two limits for statistical simulation](entries/R092/README.md)

For q=(1−a)/(1+a), the one-copy error is of order q<sup>m</sup> for fixed a. As kq<sup>m</sup> diverges and kq<sup>2m</sup> tends to zero, the minimax error tends to 1/3 if real outputs may disagree and both simulators may change the ideal label in the local output field. Real agreement or mandatory label fidelity for either simulator gives a limit of 1/2.

## Quantum queries

**[R093](entries/R093/R093.pdf)** · [Finite exceptions at the symmetric query limit](entries/R093/README.md)

For fixed exact budget T and a nonconstant symmetric promise on exactly 2T+1 weights, only finitely many cases beyond generalized Deutsch-Jozsa and complements are proposed. At T≥2 the list size is at most T<sup>O(T)</sup>.

**[R094](entries/R094/R094.pdf)** · [Minority labels on at most thirteen weight layers](entries/R094/README.md)

On 2N bits let the minority label occupy m+1≤13 weights with m<N. The proposed exact N-query cases have weights N-m,N-m+2,...,N+m. Each different fixed offset set can attain equality at most at 2m lengths.

**[R095](entries/R095/R095.pdf)** · [Truncated parity and the 36-bit classification](entries/R095/README.md)

Accept d,d+2,...,2N-d for d in {2,3,4,5} and N≥d. The stated exact adaptive quantum, nonadaptive quantum and deterministic classical costs are N, 2N-1 and 2N.

**[R096](entries/R096/R096.pdf)** · [Backward moments and high-order signs](entries/R096/README.md)

A random-subset moment representation supports strict negative definiteness on modes of order at least d-1. The extension of an earlier linear-mode sign changes at N=7.

## Quantum error correction

**[R100](entries/R100/R100.pdf)** · [Maximal dimensions with many computational basis vectors](entries/R100/README.md)

For n=2<sup>t</sup>≥32 there are n-1 physical qubits. Let A=2<sup>n-1</sup>/n. A maximal single-X-error correcting subspace containing at least A-n+2 computational basis states can have dimension A or any integer from A-n+2 through A-n/2+2.

**[R101](entries/R101/R101.pdf)** · [One dimension short and still unextendible](entries/R101/README.md)

For p=2<sup>t</sup>-1≥15 and A=2<sup>p</sup>/(p+1), a phase conflict yields an inclusion-maximal single-flip code of dimension A-1.

**[R102](entries/R102/R102.pdf)** · [The full spectrum for single bit flips](entries/R102/README.md)

At p=2<sup>t</sup>-1 with t≥4, every integer from one through 2<sup>p</sup>/(p+1) is proposed as a complex dimension of a maximal code correcting one X error. This gives 1 through 2,048 for p=15.

**[R103](entries/R103/R103.pdf)** · [The sharp fourth moment of a two-local Pauli sum](entries/R103/README.md)

Let p≥3, n=p+1 and H be a nonzero traceless real combination of one- and two-site Pauli terms. For normalized trace τ the stated upper bound on τ(H<sup>4</sup>)/τ(H<sup>2</sup>)<sup>2</sup> is (15n<sup>2</sup>-63n+68)/(n(n-1)).

**[R104](entries/R104/R104.pdf)** · [Small maximal pure codes correcting one or two errors](entries/R104/README.md)

For t=1,2 and sufficiently large physical length p, the claimed smallest maximal pure dimension is Θ(2<sup>p</sup>/p<sup>2t</sup>) for bit flips and for all Pauli errors.

**[R105](entries/R105/R105.pdf)** · [A gain from extensions outside the stabilizer class](entries/R105/README.md)

For correction of one error at an arbitrary position, two codes on 172 physical and 158 logical qubits have stabilizer extension limit 2K. The complex extension optima are 5K/2 and 3K for initial dimension K.

**[R109](entries/R109/R109.pdf)** · [Exactly five missing syndromes at fixed length](entries/R109/README.md)

Let m≥11 and N=2<sup>m-1</sup>. For N physical qubits and detection through weight six, the claimed maximum number of nonzero m-subspace targets hit by one or two errors is N-5.

**[R110](entries/R110/R110.pdf)** · [Coherent extensions retaining a fixed initial code](entries/R110/README.md)

Minimize the increment among inclusion-maximal correcting extensions containing the initial code. With high probability in the near-covering model, for realized h≥2 and short-error occupancy λ, the coherent increment has order Θ(K/(h λ)). Separate syndrome additions cost Θ(K/λ). Preserving linear or stabilizer structure costs K.

**[R111](entries/R111/R111.pdf)** · [Removing the logarithm for sparse random initial codes](entries/R111/README.md)

Fix 1≤s≤7 and δ>0. Let D count nonzero short errors and (1+δ) log₂ D≤a≤n. With high probability the minimum total size among inclusion-maximal correcting extensions retaining the random initial code is Θ(2<sup>n</sup>/D), with purity required in the quantum model.

**[R112](entries/R112/R112.pdf)** · [Small maximal distance-six through distance-eight codes](entries/R112/README.md)

For each fixed s in {5,6,7}, the minimum size among maximal codes, with purity in the quantum model, is Θ(2<sup>n</sup>/n<sup>s</sup>) for every sufficiently large n. The constructions have distance s+1 and syndrome radius s.

**[R122](entries/R122/R122.pdf)** · [Maximal pure detecting codes need not span](entries/R122/README.md)

A 27-qubit pure detecting code has dimension 2<sup>20</sup> and error span fraction 75/128 yet permits no strict complex extension. Separately the proposed minimum dimension is (1/2+O(n<sup>-1/3</sup>)) 2<sup>n</sup>/(1+nu n), for nu=1 or 3.

**[R123](entries/R123/R123.pdf)** · [The asymptotic cost of a fixed stabilizer basis](entries/R123/README.md)

In the pure codeword-stabilized class, maximality forces coverage by the code and single-error images. The proposed ratio of the two minimum maximal dimensions, restricted over unrestricted, tends to two.

**[R124](entries/R124/R124.pdf)** · [The length spectrum for one stabilizer space](entries/R124/README.md)

For rank r≥3 put b<sub>r</sub>=ceil((2<sup>r</sup>-1)/3). A pure stabilizer code detecting every single-site Pauli and maximal against arbitrary complex extensions is proposed to exist exactly at n=b<sub>r</sub> or n≥b<sub>r</sub>+2.
