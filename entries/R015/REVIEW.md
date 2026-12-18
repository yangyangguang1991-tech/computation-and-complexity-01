# CC-01-R015 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For all positive integral edge lengths and nonnegative vertex weights the squared-expectation bound equals the weighted independence number. With length three on every edge the uniform marginal is 7/16.

## Hypotheses and limits

Use the complete classical facet description. Omit a family when there is no admissible S or odd cycle. The marginal has a closed form while general branch probabilities use a feasibility program. Joint Clifford operations within a copy are allowed. No optimal finite sample count is claimed.

## Normalizing the coefficients

Let S be the selected branch vertices and s<sub>i</sub> their indicators. Since each branch vertex has degree three, ∑<sub>ij</sub>(s<sub>i</sub>+s<sub>j</sub>)=3|S|. The subdivision has n=4+∑<sub>ij</sub>(L<sub>ij</sub>−1) vertices. Consequently 2k=n−4−3|S| and 1+2|S|+k=(n−2+|S|)/2. With the single weights normalized to 1, precisely the branch vertices in S have weight 2. This calculation belongs to the admissible subdivision cases of the facet description.

## Argument

For a feasible set S of original branch vertices let s<sub>i</sub> be its indicators. After the star operations put k=sum over edges of (L<sub>ij</sub>-1-s<sub>i</sub>-s<sub>j</sub>)/2. The right side 1+2 abs(S)+k equals (n-2+abs(S))/2. The normal has weight two on S and one elsewhere. Recover S from precisely the doubled coefficients after normalization.

## Branch data and sampling

The edge and star constructions apply to subdivisions of the complete graph on four vertices. A transition to all graphs with no wheel minor would also require a gluing argument. In the constructive formula the sixteen branch masses encode choices at the original vertices. The six endpoint marginals feed the path calculations. The compact output omits the per-path arrays. For exact sampling use rational masses with a common denominator and reject random integers outside the appropriate multiple of that denominator.

## Checks and comparisons

Barahona and Mahjoub, Theorem 4.4 (p. 378) and Sections 5 and 6, classify the facets for subdivisions of K4. The use of a branch subset to index the resulting inequalities and the quantum bounds require separate arguments.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

A proper subset of new wings loses at most the stated increment. The classical facet classification uses Barahona and Mahjoub, Theorem 4.4.
