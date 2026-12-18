"""Compare the binomial formula to graph extrema, explicit shadows and witnesses."""

import json
from itertools import combinations
from math import comb

from almost_intersecting_exact import maximum_size, maximum_nonintersecting, pair_limit, extremizer_masks
from verify_exact_disjoint_graph import profiles
from verify_two_disjoint_pairs import exact_two


def masks(width, rank):
    return sorted(sum(1 << i for i in x) for x in combinations(range(width), rank))


def check_witness(n, d, m):
    family = list(extremizer_masks(n, d, m))
    assert len(family) == len(set(family)) == maximum_size(n, d, m)
    assert all(v.bit_count() == d and 0 <= v < 1 << n for v in family)
    degrees = [0]*len(family)
    for j, v in enumerate(family):
        for i in range(j):
            if not v & family[i]:
                degrees[i] += 1
                degrees[j] += 1
    assert max(degrees, default=0) <= 1 and sum(degrees) == 2*m


def check_shadows(d):
    r, q = d-1, 2*d-1
    labels = masks(q, r)
    shadows = [set() for _ in range(r+1)]
    extras = (0, 1, 2, 4, 9)
    best = [0]*len(extras)
    for m in range(len(labels)+1):
        if m:
            label = labels[m-1]
            face = label
            while True:
                shadows[r-face.bit_count()].add(face)
                if face == 0:
                    break
                face = (face-1) & label
        for j, h in enumerate(extras):
            result = 2*m + comb(q+h, r) - sum(comb(h, i)*len(shadows[i]) for i in range(r+1))
            assert result == maximum_size(2*d+h, d, m)
            if m:
                best[j] = max(best[j], result)
                if len(labels)>1:
                    end1 = maximum_size(2*d+h, d, 1)
                    end2 = 2*len(labels)
                    assert result*(len(labels)-1) <= (len(labels)-m)*end1 + (m-1)*end2
    assert best == [maximum_nonintersecting(2*d+h, d) for h in extras]
    return (len(labels)+1)*len(extras)


def verify():
    cases = [(n,d) for d,upper in ((1,6),(2,11),(3,12)) for n in range(upper+1)] + [(8,4)]
    exhaustive = [profiles(n,d) for n,d in cases]
    for row in exhaustive:
        n, d = row['n'], row['d']
        assert row['exact'] == [maximum_size(n,d,m) for m in range(pair_limit(n,d)+1)]
        assert maximum_size(n,d,-1) is None and maximum_size(n,d,pair_limit(n,d)+1) is None
        assert maximum_nonintersecting(n,d) == max(row['exact'][1:], default=None)
    two = exact_two(9,4)
    assert two['exactTwo'] == maximum_size(9,4,2) == 53
    assert len(two['orbits']) == 4 and sum(item['orbitSize'] for item in two['orbits']) == 274
    witness_count = 0
    for d in range(1,7):
        for h in ((-2,-1,0,1,2,3) if d<=4 else (0,1,2)):
            n = 2*d+h
            limit = pair_limit(n,d)
            chosen = range(limit+1) if d<=4 else sorted({0,1,2,limit//3,limit//2,limit-1,limit})
            for m in chosen:
                check_witness(n,d,m)
                witness_count += 1
    return {'status':'PASS', 'graphCases':exhaustive,
            'graphSubproblems':sum(x['subproblems'] for x in exhaustive),
            'independentTwoPairSearch':two,'witnessFamilies':witness_count,
            'directShadowValues':sum(check_shadows(d) for d in range(1,9))}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
