# CC-01-R001 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

On N independent copies, conditional on the setting, readout noise has a known law independent of the state, ideal outcome and history. For positive information value τ the minimax weighted variance under global unbiasedness is 1/(Nτ). At τ=0 global unbiasedness is impossible. Repeating one fixed product distribution costs 3/N in the example, versus 5/(2N) for general designs.

## Hypotheses and limits

The copies are independent. The basis rule does not know the state. Readout errors within a trial may be correlated. The claim concerns variance under unbiasedness. Simultaneous confidence guarantees require a separate analysis.

## The score bound

Fix a Pauli direction P at the completely mixed state. Given the past, the score increment has mean zero and second moment h<sub>sP</sub>. Increments at distinct times are orthogonal by conditioning on the later history. Differentiation of unbiasedness gives covariance one between the report and their sum. Thus its variance is at least the reciprocal of ∑_t E h<sub>s<sub>t</sub>P</sub>. The distribution of settings in this expression is evaluated at the same state for every P.

## Argument

Multiply each coverage indicator by the squared mean of its noise parity. Maximize the minimum weighted average of this array over setting frequencies to get τ. At the maximally mixed state, the score along each Pauli direction is a martingale sum. All directions see the same mean allocation. Cauchy-Schwarz supplies the converse.

## Choice of design

For a static product design, let p≤q be the probabilities of choosing X at the two sites. The bottleneck sensitivity is p times the smaller of q and 1−3q/4. At fixed q this is maximized at p=q. Up to 4/7 the objective is q². Above 4/7 it is q−3q²/4 = 1/3−3(q−2/3)²/4. The maximum is therefore 1/3 at 2/3, not at the junction 4/7. The unrestricted design has value 2/5. The score lower bound uses one expected allocation at the common maximally mixed state and applies to estimators unbiased at every state. A confidence guarantee or a biased estimator would require another argument.

## Checks and comparisons

Compare Nie et al., Appendix A.2, Corollary 8, for the fixed doubly stochastic design. The minimax bound requires a separate converse for the adaptive setting.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

At full coverage a shared flip of probability one quarter leaves information one quarter. The design comparison uses the response squared.
