"""Certify the ten-setting local degree bound using exact fractions and raw bit patterns."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import comb
from pathlib import Path


def separated_axis_masks(k):
    # For any set of occupied ordinary positions, separation holds precisely
    # at a cut with all X positions before all Z positions.
    for used in range(1, 1 << k):
        x = 0
        z = used
        while z:
            first = z & -z
            x |= first
            z ^= first
            if x.bit_count() >= 3 and z.bit_count() >= 2:
                yield x, z


def check_case(data):
    sizes = tuple(data['type'])
    k = sum(sizes)
    assert k == 10 and sizes in [(3,3,4), (4,2,4), (3,2,5)]
    options = [[(x,z) for x in range(size+1) for z in range(size-x+1)]
               for size in sizes]
    multiplicities = {}
    for sig in product(*options):
        if sig[0][0] < 1 or sig[0][1] < 1 or sig[1][0] < 1:
            continue
        if sum(x for x,z in sig) < 3 or sum(z for x,z in sig) < 2:
            continue
        count = 1
        for size, (x,z) in zip(sizes, sig):
            count *= comb(size, x) * comb(size-x, z)
        multiplicities[sig] = count
    tally = Counter()
    weights = []
    separated = list(separated_axis_masks(k))
    for word, raw in data['permutations']:
        assert len(word) == k and tuple(word.count(g) for g in 'ADR') == sizes
        weight = Fraction(raw)
        assert weight >= 0
        weights.append(weight)
        masks = [sum(1 << i for i,s in enumerate(word) if s == g) for g in 'ADR']
        hits = Counter(tuple(((x & mask).bit_count(), (z & mask).bit_count()) for mask in masks)
                       for x, z in separated)
        for sig in multiplicities:
            tally[sig] += weight * hits[sig]
    total = sum(weights)
    assert total == data['mass']
    tight = 0
    for sig, count in multiplicities.items():
        r = k - sum(x+z for x,z in sig)
        # Each site must be charged at least one unit of certificate mass.
        assert tally[sig] >= (r+1) * count, (sizes, sig)
        tight += tally[sig] == (r+1) * count
    bound = int(total) + 1 + sizes[-1]
    assert bound < 211
    return {'type':sizes, 'orbits':len(multiplicities), 'concreteColumns':sum(multiplicities.values()),
            'orders':len(weights), 'tightInequalities':tight, 'nonpartnerBound':int(total),
            'sitesIncludingPartners':bound}


if __name__ == '__main__':
    with Path(__file__).with_name('ten_setting_certificates.json').open(encoding='utf-8') as stream:
        data = json.load(stream)
    results = [check_case(case) for case in data]
    assert {r['type'] for r in results} == {(3,3,4), (4,2,4), (3,2,5)}
    print(json.dumps({'status':'PASS', 'cases':results}, indent=2))
