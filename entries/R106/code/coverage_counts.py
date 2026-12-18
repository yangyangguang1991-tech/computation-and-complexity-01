"""Enumerate all syndromes through weight six with integer bit sets."""
from pathlib import Path
import json
from functools import lru_cache

def layers(row):
    length = 1 << row['rank']
    mask = (1 << length) - 1
    @lru_cache(None)
    def low(bit):
        # Repeat a block of 'bit' ones, followed by 'bit' zeroes.
        x = (1 << bit) - 1
        step = 2 * bit
        while step < length:
            x |= x << step
            step *= 2
        return x
    def translate(x, delta):
        while delta:
            bit = delta & -delta
            delta ^= bit
            m = low(bit)
            x = ((x & m) << bit) | ((x >> bit) & m)
        return x
    errors = {s for x,z in row['columns'] for s in (x,z,x^z) if s}
    covered = 1
    for weight in range(1,7):
        source = covered
        for s in errors:
            covered |= translate(source,s)
        missed = mask ^ covered
        if weight == 5:
            gap = (missed & -missed).bit_length()-1
            expected = (26787,47) if row['model']=='X' else (3486999,238)
            assert (missed.bit_count(),gap) == expected
            assert row['gap_weight_5']==gap
        if weight == 6:
            assert missed==0
        print(row['model'],weight,covered.bit_count(),missed.bit_count())
    low.cache_clear()

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    records=json.loads(Path(__file__).with_name('witness_three.json').read_bytes())['examples']
    assert len(records)==2
    for record in records:
        layers(record)
