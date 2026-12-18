"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

def lines():
    # Rank three. A line is the kernel of one nonzero linear form.
    data = []
    for form in range(1,8):
        line = [x for x in range(1,8) if (form & x).bit_count()%2 == 0]
        moment = reduce(xor, (sum(x << (3*j) for j in range(3) if x>>j&1) for x in line))
        data.append((sum(1 << x for x in line), moment))
    out = []
    for n in range(2,6):
        amount = 0
        for multi in combinations_with_replacement(data,n):
            union = parity = 0
            for points, form in multi:
                union |= points
                parity ^= form
            amount += union == 254 and parity == 0
        out.append(amount)
    assert out == [0,7,0,49]
    return out

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = lines()
    print(json.dumps({'R124':result}, indent=2))
