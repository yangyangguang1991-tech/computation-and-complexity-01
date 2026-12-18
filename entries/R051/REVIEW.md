# CC-01-R051 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed field size q with m and n-m both diverging, the proposed optimal expected excess over seeing m distinct positions is n/(n-m) times the sum of 1/(q<sup>j</sup>-1) over j≥1, up to a vanishing error inside the multiplier.

## Hypotheses and limits

The optimization and limit interchange require two tail bounds. Fixed codimension is excluded. The two erasure expansions assume 1/q<λ<1 and 1<λ<q respectively. The endpoints require new analysis.

## The distinct-position baseline

With i positions already seen, the probability that the next uniform read reveals a new one is (n−i)/n. The corresponding geometric waiting time has expectation n/(n−i). Summing for 0 ≤ i < m gives n(H<sub>n</sub>−H<sub>n−m</sub>). This baseline accounts only for distinctness, regardless of linear dependence.

## Argument

Independent uniform reads with replacement have distinct-position baseline n(H<sub>n</sub>-H_(n-m)). This is a collection time. At q=2 the additional series is about 1.6067. Gross et al., Theorem VII.3, treats the fixed-rate reading question.

## Checks and comparisons

Gross et al., Theorem VII.3 on PDF page 20, is the direct fixed-rate benchmark with coefficient q/(q-1)<sup>2</sup>. Results on bias of random linear codes address a different objective.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The projection comparison is for independent draws. Distinct-column sampling incurs a collision term and the critical offset includes zero.
