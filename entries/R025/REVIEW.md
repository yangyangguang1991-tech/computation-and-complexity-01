# CC-01-R025 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Each member of a d-uniform family has at most one disjoint partner. For n≥2d put N=C(2d-1,d) and h=n-2d. If N-m has binomial expansion sum C(a<sub>j</sub>,j), the proposed maximum with m pairs is 2m + sum C(h+a<sub>j</sub>,a<sub>j</sub>-j).

## Hypotheses and limits

For n<2d only m=0 is possible. The size and an extremal construction do not classify every equality family for intermediate m. The upper bound depends on the exterior-algebra argument. The construction alone gives only the lower bound.

## The paired subspace

Order the paired vectors by disjoint partners. Their pairing matrix splits into two-by-two blocks with zero diagonal and nonzero off-diagonal entries. Each block is nonsingular, so these vectors span a nondegenerate subspace of dimension 2m. In a nondegenerate space of dimension 2N its orthogonal complement has dimension 2(N−m). An isotropic subspace there has dimension at most N−m by containment in its own orthogonal complement.

## Argument

The 2m paired exterior products give nonsingular Gram blocks. The remaining image is isotropic in the complement, of rank at most N-m. The upper proof uses algebraic shifting and Kruskal-Katona. A colex construction gives equality. On six vertices with d=2 the successive values are 5,4,5,6.

## Two extremal questions

The disjointness graph of the family is a matching together with isolated vertices. Specifying exactly m disjoint pairs fixes 2m members in nontrivial components. Requiring at least one pair instead calls for maximization over all feasible positive m. The two endpoint constructions and the changeover criterion belong to this second optimization.

## Checks and comparisons

Count the disjoint pairs directly in the extremal family. In the upper bound distinguish the dimension of the nonsingular paired subspace from the maximum dimension of an isotropic subspace.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The disjointness graph has maximum degree one. Exact enumeration checks 33 graph cases, 262 witness families and 43,980 shadow values.
