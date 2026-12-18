# CC-01-R032 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Take m distinct r-site supports with independent uniform q-ary settings across sites and trials. For fixed q,r and m tending to infinity, the endpoint constants multiplying ln m are q<sup>r-1</sup>/(-ln(1-1/q)) and 1/(-ln(1-q<sup>-r</sup>)).

## Hypotheses and limits

The interpolation result assumes the indicated biregular families. All logarithms here are natural. The output counts settings for coverage and carries no estimation accuracy guarantee.

## The disjoint-support endpoint

For one prescribed word the miss probability after t trials is (1−q<sup>−r</sup>)<sup>t</sup>. On disjoint supports these events are independent. The probability that all m requests are met is therefore [1−(1−q<sup>−r</sup>)<sup>t</sup>]<sup>m</sup>. Its transition occurs when t differs from ln(m)/[−ln(1−q<sup>−r</sup>)] by a bounded quantity for any fixed interior completion probability.

## Argument

Shared cores and disjoint supports attain the fast and slow endpoints. At q=3 and r=2 the constants are 7.398910 and 8.490187. The universal lower argument needs projection dispersion and a second moment in addition to the shared-core example.

## Checks and comparisons

Compare the shared-core and disjoint-support constructions with the two constants at q=3 and r=2. Trace the dependence assumptions in the second-moment estimate.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Minimality supplies at least one private point per selected set. Choose one each before applying the degree bound and retaining an r-partite subhypergraph.
