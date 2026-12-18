"""Evaluate the two printed length-17 codes without a code-design generator."""
from fractions import Fraction
from itertools import combinations

A = ('00000000000000000', '00001111110001111', '01110001110110011',
     '10110110011010101', '11011010101101001', '11101101001111110')
B = (A[0], '00001111110001110', *A[2:])


def error(rows):
    words = [int(w, 2) for w in rows]
    n = 17
    assert len(set(words)) == 6 and all(len(w) == n for w in rows)
    # First evaluation, by the complete enumeration of retained coordinates.
    numerator = sum((6 - len({w & mask for w in words})) * 3 ** (n - mask.bit_count())
                    for mask in range(1 << n))
    exact = Fraction(numerator, 6 * 4 ** n)
    # Second evaluation, by inclusion-exclusion on the six messages.
    # Within each nonempty fiber of size h the alternating sum is one.
    survival = Fraction(0)
    for k in range(1, 7):
        for subset in combinations(words, k):
            differences = 0
            for w in subset[1:]:
                differences |= w ^ subset[0]
            survival += (-1) ** (k + 1) * Fraction(3, 4) ** differences.bit_count()
    assert exact == 1 - survival / 6
    return exact


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use a Python interpreter with assertions enabled.')
    ea, eb = error(A), error(B)
    assert ea == Fraction(11060999631, 103079215104)
    assert eb == Fraction(11052122598, 103079215104)
    assert ea - eb == Fraction(2959011, 34359738368) > 0
    print('Error difference A minus B =', ea - eb)
