"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

def erasures():
    common = [7,11,13,14,19,21,22,25,26,28,7,11,13,19,21,25]
    nums = []
    for last in [30,14]:
        columns = common+[last]
        rows = [sum(((col >> i) & 1)<<j for j,col in enumerate(columns)) for i in range(5,-1,-1)]
        direct = sum((6-len({x & mask for x in rows}))*3**(17-mask.bit_count())
                     for mask in range(1<<17))
        alt = 0
        for subset in range(1,64):
            if subset.bit_count() == 1:
                continue
            diff = sum((c & subset) not in (0,subset) for c in columns)
            alt += (-1)**subset.bit_count() * 3**diff * 4**(17-diff)
        assert direct == alt
        nums.append(direct)
    assert nums == [11060999631,11052122598]
    gap = Fraction(nums[0]-nums[1], 6*4**17)
    assert gap == Fraction(2959011,34359738368)
    return dict(numerators=nums,denominator=6*4**17,gap=str(gap))

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = erasures()
    print(json.dumps({'R049':result}, indent=2))
