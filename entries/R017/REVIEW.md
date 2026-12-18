# CC-01-R017 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Starting from FRAC, for d≥0 and s,t≥1 both linear ranks are d+s+t-2. The proposed semidefinite rank is d when s=t=1 and d+1 otherwise. The formulation has linear size.

## Hypotheses and limits

The relevant results are in arXiv:2501.07413v3, Lemma 13, Proposition 20 and Theorem 21. The local sign correction does not by itself justify the induction for the lower bound. The finite test does not disprove the cited theorem.

## The sign test

The two denominators are positive. Subtracting two from the two ratios gives −2/1391 and 2/1389, respectively. A strict lower-bound step requiring a ratio above two must use the latter sign in this example. This calculation is local to the perturbation and leaves the global induction as a distinct assertion.

## Argument

Au and Tuncel's lower-bound framework is prior work. The printed sign in Lemma 13 gives 2780/1391 < 2 in the six-vertex test. The proposed sign yields 2780/1389 > 2. All seven leading principal minors and twelve cone columns can be tested separately.

## Attribution and the perturbed matrix

The high-on-a-stable-set, low-elsewhere construction is the symmetric matrix method of the cited Lemma 25. Theorem 27 supplies the lower bound n−2 for repeated stretches of a complete graph. The linear lower bound here specializes that method. For the separate semidefinite argument in Lemma 13 of the cited version, 2780/1391<2 follows from 2780<2782, whereas 2780/1389>2 follows from 2780>2778. This checks the effect of the sign in that step. Neither inequality by itself settles the theorem.

## Checks and comparisons

In Lemma 13 of arXiv:2501.07413v3 the two perturbation signs give 2780/1391 < 2 and 2780/1389 > 2 on the six-vertex example. The cone-column calculation addresses this local step. The general induction still requires a separate check and no conclusion about the falsity of the theorem follows.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The printed and reversed signs give 2780/1391 and 2780/1389 respectively. The local comparison concerns the lower-bound argument. Splitting gives the upper bound.
