# CC-01-R110 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Minimize the increment among inclusion-maximal correcting extensions containing the initial code. With high probability in the near-covering model, for realized h≥2 and short-error occupancy λ, the coherent increment has order Θ(K/(h λ)). Separate syndrome additions cost Θ(K/λ). Preserving linear or stabilizer structure costs K.

## Hypotheses and limits

The branches h=0 and h=1 are separate. The reported 4,096 is achievable. It is not certified as the exact minimum. Testing the saved witness and searching for it have different costs.

## Comparing augmentation scales

In the proposed regime, division of K/λ by K/(hλ) gives h. The gain can diverge only when h grows. Division of K by K/λ gives λ, which diverges for logarithmic occupancy. These ratios concern increments in dimension and need not be the ratios of the final dimensions.

## Argument

At 32 sites a coherent maximal extension can have total dimension 36,864. The classical lower bound of 4,734 added words requires maximality. The feasible coherent increment of 4,096 certifies a strict separation.

## Checks and comparisons

For the systematic 32-bit check matrix, the integer 48164 is a single admissible addition. Maximality imposes three covering constraints. Combining them with weights 20, 21 and 11 gives a lower bound of 4,734 additional classical words.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The gain is an order estimate in the specified sparse random model. The explicit value 4,096 is attainable.
