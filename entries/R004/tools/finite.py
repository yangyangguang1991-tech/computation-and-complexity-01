"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

def greedy():
    @lru_cache(None)
    def races(remaining):
        if not remaining:
            return {0: Fraction(1)}
        out = defaultdict(Fraction)
        for v in remaining:
            rest = tuple(u for u in remaining if abs(u-v) > 1)
            for mask, prob in races(rest).items():
                out[mask | 1 << v] += prob * rates[v] / sum(rates[j] for j in remaining)
        return out
    rates = (10,10,1,10,10)
    law = races(tuple(range(5)))
    gap = sum(abs(q - Fraction(1,4)) for q in law.values()) / 2
    assert len(law) == 4 and gap == Fraction(103,3444)
    return str(gap)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = greedy()
    print(json.dumps({'R004':result}, indent=2))
