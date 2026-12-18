# CC-01-R041 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For independent stationary sites on r-uniform requests, a q<sup>r</sup>-row schedule requires and, under the stated model, is realized by an a<sub>p</sub>-fold coloring with at most r a<sub>p</sub> colors for every prime exponent a<sub>p</sub> in q.

## Hypotheses and limits

Heterogeneous alphabets require checking every edge's prime layers and the local state budgets. An ordinary coloring alone is insufficient.

## Sliding the shortest window

A complete window of q<sup>r</sup> rows contains each of the q<sup>r</sup> possible words once. The next complete window deletes one word and adds one. Equality of their multiplicity vectors forces the added word to equal the deleted word. Thus each supported coordinate repeats with period dividing q<sup>r</sup>.

## Argument

Exact coverage forces a bijection in every consecutive shortest window. Sliding by one repeats the departing tuple. Hence each site on an edge has periodic support. Independent phases then impose the prime-layer conditions. For alphabet sizes two and three on one edge, periods two and three cover all six tuples by coprimality.

## Checks and comparisons

Compare two shortest windows shifted by one time step. Identify the tuple that must reappear, then verify that the resulting periodic supports work for all allowed phases.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Each incident vertex occupies exactly a layers and each edge occupies all ra layers. Mixed frequencies may lengthen the actual period.
