"""Enumerate rank-three line multisets with coverage and zero alternating sum."""
from itertools import combinations, combinations_with_replacement
from functools import reduce
from operator import xor

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

lines = sorted({tuple(sorted((a, b, a ^ b))) for a, b in combinations(range(1, 8), 2)})
assert len(lines) == 7


def exterior(line):
    a, b, _ = line
    return sum(((((a >> i) & (b >> j)) ^ ((a >> j) & (b >> i))) & 1) << h
               for h, (i, j) in enumerate(combinations(range(3), 2)))


def valid(config):
    return (len(set().union(*config)) == 7
            and reduce(xor, map(exterior, config)) == 0)


counts = [sum(map(valid, combinations_with_replacement(lines, size))) for size in range(2, 6)]
assert counts == [0, 7, 0, 49]
print('Multiset counts for lengths two through five =', counts)
