# CC-01-R026 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

A graph with 45 vertices and 189 edges takes nine direct settings while its coloring template takes eleven. The decision problem is linear-time through eight settings and NP-complete at nine even on complete hardware.

## Hypotheses and limits

The graph is an explicit witness. No smallest order is claimed here. For budgets at least ten the hardness statement allows the hardware to be part of the input. Settings and sampled copies are different resources.

## Checking a column pair

A site label of length nine describes one axis in each of nine settings. Two labels cover all ordered pairs of three axes exactly when the nine ordered pairs are distinct. Indeed the target set has size nine. This test is symmetric under exchange of the two columns, since swapping the coordinates permutes the target set.

## Argument

Rebuild edges by checking all nine ordered axis pairs on the supplied columns. A five-coloring works and fixing a four-clique starts a four-color exclusion. At nine rows the endpoint count leads to the same homomorphism test with Bell measurements.

## Checks and comparisons

The 45-site graph is recovered by retaining compatible pairs of setting columns. The Bell setting verifier separately checks small inputs and the lower certificates. Its finite checks alone do not prove NP-completeness.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The nine-row balance condition applies after replacement by product measurements. In the Bell model the degree obstruction supplies the lower bound.
