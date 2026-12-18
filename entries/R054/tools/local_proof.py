"""Check the bound for all multisets of up to four ternary or binary rows.

With n=3 and j=2,3 the inequality can be checked by an integer power
comparison after clearing the positive denominators.
"""
from itertools import combinations, combinations_with_replacement, product


if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def verify(rows, q, j):
    n = 3
    h = n - j + 2
    sets = list(combinations(range(n), j))
    cap = len(sets) * q ** j
    hit = sum(len({tuple(row[i] for i in support) for row in rows}) for support in sets)
    a = (cap - hit) * q ** 2 * (h - 1) + cap
    # a / (cap*h) >= 2^(-2*q*K/q^j)
    assert (a ** (q ** j)) * 2 ** (2 * q * len(rows)) >= (cap * h) ** (q ** j)


count = 0
for alphabet in (2, 3):
    for k in range(1, 5):
        for array in combinations_with_replacement(product(range(alphabet), repeat=3), k):
            for layer in (2, 3):
                verify(array, alphabet, layer)
                count += 1
print(count, 'array-layer instances.')
