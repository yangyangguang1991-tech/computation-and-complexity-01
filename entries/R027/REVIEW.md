# CC-01-R027 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For q=2<sup>B</sup>>1 nodes and the full quadratic Majorana sector with even m, exact balance requires and suffices that m be a square and q divide its square root. Transverse-field Ising potential exchange reduces to a cut.

## Hypotheses and limits

A single node is trivial. The premise uses the full independent generator set. A fixed parity sector needs a separate count. Cross-color tree gates, coupled terms and measured byte traffic are distinct metrics.

## A character coefficient

Let z<sub>i</sub> be the sign of a nontrivial character on the label of item i. Expanding the square gives 2∑<sub>i&lt;j</sub>z<sub>i</sub> z<sub>j</sub> = (∑ z<sub>i</sub>)²−m. A uniform load on the group has zero coefficient at every nontrivial character. Thus any exact balance in this sector forces m to be an integer square. Let u=√m. Each nontrivial Walsh coefficient is ±u. Fourier inversion yields q times each label count as u(u+S), where S is a sum of q−1 signs. For even m, u is even and S is odd. Since q is a power of two, divisibility forces q to divide u. Conversely placing u extra copies at zero and (m−u)/q copies at every label gives each nontrivial character sum u, so the unordered pair counts are uniform.

## Argument

Every nontrivial character has load coefficient (Sχ<sup>2</sup>-m)/2. Vanishing forces m=s<sup>2</sup>. Inversion gives q n(y)=s(s+T) with T odd. Even s then forces q to divide s. The uniform correction construction attains balance.

## Checks and comparisons

Compute the coefficient for each nontrivial character. Check the parity of the inverse transform and identify exactly where the assumption that the square root is even is used.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The one-generator extension has zero quadratic load. For an edge rotation each remaining index produces one pair of coupled terms.
