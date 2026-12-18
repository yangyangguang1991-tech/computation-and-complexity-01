"""Check the periodic events and the maximal-set counts on short cycles."""
from fractions import Fraction
from itertools import permutations


if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def run(order, n):
    chosen = set()
    for i in order:
        if (i - 1) % n not in chosen and (i + 1) % n not in chosen:
            chosen.add(i)
    return tuple(sorted(chosen))


def maximal_count(n):
    U = (1 << n) - 1
    total = 0
    for x in range(1 << n):
        right = ((x << 1) & U) | (x >> (n - 1))
        left = (x >> 1) | ((x & 1) << (n - 1))
        total += (x & right) == 0 and (x | right | left) == U
    return total


orders = list(permutations(range(6)))
for r in range(3):
    target = (r, r + 3)
    p = Fraction(sum(run(o, 6) == target for o in orders), len(orders))
    assert p == Fraction(1, 9)
assert Fraction(1, maximal_count(6)) - p == Fraction(4, 45)
counts = {i: maximal_count(i) for i in range(3, 19)}
for i in range(6, 19):
    assert counts[i] == counts[i - 2] + counts[i - 3]
for k in range(2, 7):
    assert counts[3 * k] < 3 ** k
print('All orders at length six and maximal-set counts through length eighteen.')
