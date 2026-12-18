"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

def field_four():
    # Encode eight field symbols in little-endian two-bit lanes.
    table = ((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
    def pack(values):
        return sum(v << (2*i) for i,v in enumerate(values))
    moves = {pack((t, table[t][i], table[t][j])) for t in (1,2,3)
             for i in range(4) for j in range(4)}
    assert {x^y for x in moves for y in moves} == set(range(64))
    moves.update(t << (2*i) for i in range(3,8) for t in (1,2,3))
    assert len(moves) == 63
    selected = set()
    for suffix in product(range(4),repeat=5):
        r = reduce(xor, suffix)
        good = (reduce(xor,suffix[:4]) == 0 and
                suffix[1]^table[2][suffix[2]]^table[3][suffix[3]]^suffix[4] == 0)
        for a,z in product(range(4),repeat=2):
            if (r == a if z < 2 else good):
                selected.add(pack((0,a,z,*suffix)))
    counts = [0]*65536
    for state in selected:
        for move in moves:
            counts[state ^ move] += 1
    assert all((x in selected) == (counts[x] == 0) for x in range(65536))
    assert len(selected) == 2560
    return dict(states=65536,centers=len(selected),density=str(Fraction(len(selected),65536)))

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = field_four()
    print(json.dumps({'R121':result}, indent=2))
