# CC-01-R105 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For correction of one error at an arbitrary position, two codes on 172 physical and 158 logical qubits have stabilizer extension limit 2K. The complex extension optima are 5K/2 and 3K for initial dimension K.

## Hypotheses and limits

The matrix audit and the analytical cross-operator upper bounds are distinct. The comparison retains the original code. It does not optimize all codes at the given length.

## The stabilizer dimension constraint

A stabilizer code on 172 physical qubits with 158 logical qubits has dimension K = 2<sup>158</sup>. Strict stabilizer extensions have dimensions that are larger powers of two. Both 5K/2 and 3K lie strictly between 2K and 4K. Thus a complex upper bound below 4K excludes every stabilizer extension larger than 2K.

## Argument

The first has three missing syndromes and no triangle. The second has five and one triangle. The corresponding gains of 25 and 50 percent use 2K as the baseline. The systematic records also contain the parallel 236-bit examples.

## Checks and comparisons

Use witness_systematic.json for the 172- and 236-site examples. The witness_audit.py check covers the recorded syndrome sets. The complex extension upper bounds need separate arguments.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The missing labels are computed through weight two inclusive. At length 172 the two examples omit three and five labels.

## Interpreting the data

The observed frequencies of the higher stopping rank at lengths 79, 119 and 261 are 595/800, 565/800 and 467/800. The corresponding finite evaluations of the asymptotic expression are 34.4%, 38.3% and 37.9%.
