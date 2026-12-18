# CC-01-R042 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For two-site shortest schedules the required uniform history length is three for alphabets 3 and 4, and two for the other q≥2. The odd-alphabet circular-word condition has exceptional pairs (3,2) and (3,3).

## Hypotheses and limits

The two ternary exclusions need their complete finite searches. The composite alphabet four exception in the two-body problem is a different obstruction. Heterogeneous budgets have their own layer constraints.

## Local continuation

If a deterministic rule uses the last h symbols, equal histories must be followed by the same symbol. Conversely, on a periodic word with this property one can define the transition on every visited history by its observed successor and extend arbitrarily on unused histories. This establishes the equivalence for the given word, independently of which periods an exact schedule can realize.

## Argument

A de Bruijn history condition enforces unique local continuation. The equally spaced columns must also be permutations. These are separate filters in the clock enumeration and the phase checks.

## Checks and comparisons

Test unique continuation by grouping histories with identical visible suffixes. Check the equally spaced columns separately for repeated or missing symbols.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Exclusion of memory two and the explicit memory-three construction agree for alphabet size four.
