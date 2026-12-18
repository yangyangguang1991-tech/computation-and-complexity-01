# CC-01-R073 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

After equalizing register dimensions by padding, sorted Schmidt pairing is proposed to be optimal when at most five amplitudes differ from a common value. Deviations can have either sign or be zero entries.

## Hypotheses and limits

Further zero padding can change the hypothesis. A larger relaxed optimum is a limitation of those inequalities. It gives no counterexample for a physical frame.

## Padding and multiplicity

Padding the smaller register with zero Schmidt coefficients leaves the normalized state and all positive Schmidt coefficients unchanged. After padding to length d, at most five exceptions to a common amplitude is equivalent to a multiplicity of at least d−5 for one amplitude. Zeros must be included in this multiplicity test.

## Argument

Count the common values after padding to dimension d. At least d-5 must coincide. The five-column optimization with only marginal inequalities permits points that need not arise from one Pauli frame. Integer dual certificates support the restricted comparison.

## Checks and comparisons

Count equal amplitudes after padding. Test whether a candidate point of the marginal relaxation can come from a single Pauli frame.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The nonnegative-deviation system has 112,959 comparisons. The arbitrary-sign system uses its own compressed integer certificate and 1,634,462 comparisons.
