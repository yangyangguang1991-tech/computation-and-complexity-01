"""Compute the four-time avoidance probability by forward propagation."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

a = (0, F(1, 2), F(1, 2))
b = (F(3, 14), F(11, 14), 0)
states = list(product(range(3), repeat=2))
for target in states:
    keep = [x for x in states if x != target]
    mass = {x: F(1, 9) for x in keep}
    for step in range(3):
        mass = {(i, j): sum(mass[x, y] * a[(i - x) % 3] * b[(j - y) % 3]
                            for x, y in keep) for i, j in keep}
    assert sum(mass.values()) == F(193, 336)
print('Exact four-time avoidance for all nine targets.')
