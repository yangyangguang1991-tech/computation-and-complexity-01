# CC-01-R098 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Put n=2<sup>t</sup>, t≥3 and A=2<sup>n-1</sup>/n. A binary distance-at-least-three code of length n-1 missing at most n/2-2 words from A is claimed to have a unique perfect completion.

## Hypotheses and limits

n denotes the extended length. The example certifies sharpness at n=8. Completion, uniqueness and classification of boundary failures have separate proofs.

## Deficiency at the first length

For n = 8 the perfect size at physical length seven is 2⁷/8 = 16. The stated deficiency threshold n/2−2 equals two, hence the asserted guarantee begins at size fourteen. Deleting four words and inserting one gives size thirteen. This is exactly the first size outside the guarantee.

## Argument

At the next deficiency the proposed failure structure deletes n/2 words and inserts one word with a unique recovery description. Puncturing the three extended codes of length eight leaves 0,3,3 admissible additions at length seven, so the threshold fourteen cannot be lowered there.

## Checks and comparisons

Track the words removed, inserted and recovered. After puncturing, enumerate the admissible additions separately for each example.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

At length eight the exhaustive normalized search distinguishes 13,650 unique completions and 2,730 noncompletable cases.
