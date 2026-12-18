"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

def obstruction():
    for n in (15,16):
        r = 3**7 if n == 15 else 2*3**7
        assert (11*3**n)**4 < (4*r)**4 * 2**59 and 59*r < 4*2**n
    assert (3**24).bit_length() == 39 and 354294*39 == 13817466 < 2**24
    return 13817466

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = obstruction()
    print(json.dumps({'R063':result}, indent=2))
