"""Enumerate the signed diagonal one- and two-body coefficient cube at p=3."""
from itertools import product
from fractions import Fraction

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

best = Fraction(0)
for coeff in product((-1, 0, 1), repeat=6):
    if not any(coeff):
        continue
    spectrum = []
    for x, y, z in product((-1, 1), repeat=3):
        features = (x, y, z, x*y, x*z, y*z)
        spectrum.append(sum(a*b for a, b in zip(coeff, features)))
    assert sum(spectrum) == 0
    second = sum(u**2 for u in spectrum)
    ratio = Fraction(8 * sum(u**4 for u in spectrum), second**2)
    assert ratio <= Fraction(14, 3)
    best = max(best, ratio)
assert best == Fraction(14, 3)
print('728 nonzero diagonal coefficient vectors. Maximum =', best)
