# CC-01-R024 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The relevant quantity is the running maximum of b minus the lower-shadow size of the first b sets in colex order. Only a new record increases capacity.

## Hypotheses and limits

The increment refers to maximum matching size. Adding an arbitrary hardware edge may leave it unchanged. The limiting distribution is normalized by the available matching budget.

## Mass of a surviving prefix

At positive height h, assign a prefix of length L mass h/2<sup>L+1</sup>. The two children have masses (h+1)/2<sup>L+2</sup> and (h−1)/2<sup>L+2</sup>. Their sum is the parent mass, and the child of height zero has mass zero. At the initial height two the mass is one. These identities verify consistency of the proposed limiting cylinders.

## Argument

Read the binary path from height two, most significant digit first. A one steps up and a zero down. A record ends at one while staying positive. For r=3 the first gain is at 15, there are 14 gains, and saturation occurs at 35. A surviving prefix of length L and height h has limiting mass h/2<sup>L+1</sup>.

## Checks and comparisons

Apply the record criterion to the predecessor and successor of the first gain. Be sure to read the highest bit first and to test every intermediate height.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The finite ballot correction is 5/8 for the one-digit prefix 0 at r=3. Multiplication by 4/7 gives mass 5/14. The limiting prefix factor is unchanged.
