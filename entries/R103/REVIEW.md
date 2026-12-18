# CC-01-R103 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Let p≥3, n=p+1 and H be a nonzero traceless real combination of one- and two-site Pauli terms. For normalized trace τ the stated upper bound on τ(H<sup>4</sup>)/τ(H<sup>2</sup>)<sup>2</sup> is (15n<sup>2</sup>-63n+68)/(n(n-1)).

## Hypotheses and limits

The identity coefficient is excluded. The diagonal example gives sharpness. Controlling noncommuting terms and identifying every equality case require the coefficient-compression proof.

## A three-qubit equality example

Let H equal the sum of the three Z operators and their three pair products. If the sum of the three eigenvalue signs is s, then H has eigenvalue s+(s²−3)/2. The spectrum is 6 once, −2 three times and zero four times. The normalized second and fourth moments are 6 and 168, so the ratio is 14/3. Substituting n = 4 into the bound gives the same value.

## Argument

At p=3 add every Z<sub>i</sub> and Z<sub>i</sub> Z<sub>j</sub> once. The spectrum is 6 once, -2 three times and zero four times. The second and fourth moments are 6 and 168, giving 14/3 as predicted.

## Checks and comparisons

Enumerate the eight computational basis states and their eigenvalues. Normalize both moments by eight before dividing the fourth moment by the square of the second.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The lower bound concerns maximal pure codes. The fourth moment uses both repeated edges and four-cycles.
