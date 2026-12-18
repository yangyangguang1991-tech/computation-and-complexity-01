# CC-01-R099 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For n=2<sup>t</sup>≥32, length n-1 and A=2<sup>n-1</sup>/n, the proposed three largest sizes of inclusion-maximal single-error codes are A, A-n/2+1 and A-n+4.

## Hypotheses and limits

Smaller nonmaximal codes can occupy intermediate sizes. The examples give existence. Excluding all intervening maximal codes and proving unique recovery need the full structural argument.

## The first large length

At extended length 32 the perfect size is 2<sup>31</sup>/32 = 67108864. Replacing a set of sixteen words by one new word decreases this by fifteen. Counting alone cannot show that no further word is admissible. That requires exclusion of all remaining centers at distance at least three. At physical length 31 the translation action of the linear Hamming code reduces the two-insertion test to 3,720 ordered representatives. This is an orbit calculation, not an enumeration of the entire code.

## Argument

At n=32, A=67,108,864. Deleting sixteen and inserting one yields A-15. Deleting thirty and inserting two yields A-28. The structural argument bounds the shared conflicts of the two insertions.

## Checks and comparisons

Count the conflicts of each insertion and their overlap. Recompute the resulting deficits at length 32, counting a shared conflict only once.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The single- and double-outsider arguments use inclusion maximality. The separate odd-cycle exclusions apply at the specified lengths.
