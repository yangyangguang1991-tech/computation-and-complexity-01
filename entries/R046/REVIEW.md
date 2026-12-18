# CC-01-R046 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed permitted missing fraction δ, O(3<sup>w</sup>) rows suffice for the required fraction of fully covered supports simultaneously at every j≤w.

## Hypotheses and limits

Construction time includes a 3<sup>min(m,n-m)</sup> term in the relevant regime. The row count is a coverage guarantee with a prescribed missing fraction.

## Rank failure for random columns

Expose j independent uniform columns in the m-dimensional ternary space. Conditional on independence so far, column i+1 falls in their span with probability 3<sup>i−m</sup>. A union bound gives failure probability at most (3<sup>j</sup>−1)/(2·3<sup>m</sup>). At m = w+c this is below 1/(2·3<sup>c</sup>) for every j ≤ w.

## Argument

Choose m=w+c with 1/(2 times 3<sup>c</sup>)≤δ. A ternary rank defect d≥1 contributes at least one to (3<sup>d</sup>-1)/2. A random w-set controls a uniform j-subset because dependence persists in supersets. Fix entries by conditional expectations. Use the full table when m>n.

## Checks and comparisons

For a fixed rank defect, count the nonzero kernel vectors up to scalar multiples. Check that extending a dependent set to size w cannot restore independence.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The dual matrix is the negative transpose block followed by the identity. Failure probabilities depend on the full deficiency of each support.
