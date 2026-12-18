"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

def spread(center):
    # Each image is a 6-bit vector. Bits 0..2 are X, bits 3..5 are Z.
    # Zero-cost local H and phase generate all one-qubit symplectic maps.
    def unit(v, gate):
        name, i, j = gate
        xi, zi = (v >> i) & 1, (v >> (i+3)) & 1
        if name == 'H':
            return v ^ ((xi ^ zi) * (9 << i))
        if name == 'S':
            return v ^ (xi << (i+3))
        return v ^ (xi << j) ^ (((v >> (j+3)) & 1) << (i+3))
    local = [(g,i,i) for g in ('H','S') for i in range(3)]
    gates = [('CNOT',i,j) for i in range(3) for j in range(3)
             if i != j and center in (i,j)]
    frontier = {(1,8): []}
    for cost in range(5):
        work = list(frontier)
        for pair in work:
            for g in local:
                new = tuple(unit(v,g) for v in pair)
                if new not in frontier:
                    frontier[new] = frontier[pair] + [g]
                    work.append(new)
        if (7,56) in frontier:
            assert cost == 4
            return [' '.join(map(str,g if g[0]=='CNOT' else g[:2])) for g in frontier[7,56]]
        nxt = {}
        for pair, word in frontier.items():
            for g in gates:
                nxt.setdefault(tuple(unit(v,g) for v in pair),word+[g])
        frontier = nxt
    raise AssertionError('No extension')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = dict(fork=spread(0),path=spread(1))
    print(json.dumps({'R008':result}, indent=2))
