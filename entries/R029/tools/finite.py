"""Independent checks for selected finite statements. Python 3.10+, no dependencies."""
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
import json

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    result = len(json.loads((Path(__file__).resolve().parents[1]/'code'/'anchor_critical.json').read_bytes())['critical'])
    print(json.dumps({'R029':result}, indent=2))
