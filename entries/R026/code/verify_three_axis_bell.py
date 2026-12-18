"""Check whole stabilizer groups, local lower bounds and graph classifications."""

import json
from itertools import combinations, permutations, product
from collections import Counter

from three_axis_bell_readouts import solve

AX = 'XYZ'
BITS = {'X':1,'Y':3,'Z':2}


def all_settings(vertices):
    if not vertices:
        yield {}, []
        return
    first, *rest = vertices
    for axes, bells in all_settings(rest):
        for a in AX:
            yield {**axes, first:a}, bells
    for other in rest:
        remain = [i for i in rest if i != other]
        for axes, bells in all_settings(remain):
            for p in permutations(AX):
                yield axes, [[first,other,''.join(p)],*bells]


def single(i,a):
    return BITS[a] << (2*i)


def make_basis(ordinary, blocks, hardware):
    n = len(ordinary)
    seen = {i for i,a in enumerate(ordinary) if a != '-'}
    generators = [single(i,ordinary[i]) for i in seen]
    for u,v,word in blocks:
        assert 0 <= u < v < n and (u,v) in hardware
        assert u not in seen and v not in seen and set(word) == set(AX) and len(word) == 3
        seen.update((u,v))
        generators.extend(single(u,a)^single(v,b) for a,b in zip(AX[:2],word[:2]))
    assert len(seen) == n and len(generators) == n
    basis = {}
    for value in generators:
        while value and value.bit_length() in basis:
            value ^= basis[value.bit_length()]
        assert value
        basis[value.bit_length()] = value
    return basis


def contains(basis, value):
    while value and value.bit_length() in basis:
        value ^= basis[value.bit_length()]
    return not value


def edge_words(edge):
    u,v = edge
    return [single(u,a)^single(v,b) for a in AX for b in AX]


def check_plan(n, demand, hardware, expected):
    data = solve(n,demand,hardware)
    assert data['minimumThroughNine'] == expected, (n,demand,hardware,expected,data)
    if expected is None:
        assert data['lowerBound'] == 10 and data['settings'] is None
        return
    to_cover = {single(i,a) for i in range(n) for a in AX}
    for e in demand:
        to_cover.update(edge_words(e))
    assert len(data['settings']) == expected
    for row in data['settings']:
        assert len(row['ordinary']) == n
        basis = make_basis(row['ordinary'],row['bell'],hardware)
        to_cover = {v for v in to_cover if not contains(basis,v)}
    assert not to_cover


def lower_certificates():
    result = []
    for n, edges, factor in ((2,[(0,1)],2),(3,[(0,1),(0,2)],1),
                             (4,[(0,1),(0,2),(0,3)],0),(3,[(0,1),(1,2),(0,2)],0)):
        weights = {v:1 for e in edges for v in edge_words(e)}
        weights.update({single(0,a):factor for a in AX})
        largest, rows = 0,0
        for axes, bells in all_settings(list(range(n))):
            ordinary = ''.join(axes.get(i,'-') for i in range(n))
            base = make_basis(ordinary,bells,set(combinations(range(n),2)))
            # Check the full span separately for these small local motifs.
            span = {0}
            for v in base.values():
                span |= {w^v for w in span}
            assert len(span) == 2**n
            score = sum(weights.get(x,0) for x in span)
            largest = max(largest,score)
            rows += 1
        assert largest == 3
        result.append({'n':n,'links':edges,'checkedSettings':rows,'largestWeight':largest,
                       'lowerBound':sum(weights.values())//largest})
    return result


def expected_small(n, demand, hardware):
    if not demand:
        return 3 if n else 0
    if n==5 and len(demand)==10:
        return None
    deg = [sum(i in edge for edge in demand) for i in range(n)]
    if not demand<=hardware or max(deg)>=3:
        return 9
    if max(deg)==1:
        return 5
    if any(set(combinations(c,2))<=demand for c in combinations(range(n),3)):
        return 9
    return 8 if n==5 and min(deg)==2 and len(demand)==5 else 7


def main():
    counts = Counter()
    for n in range(6):
        complete = list(combinations(range(n),2))
        for flags in product(range(3) if n<5 else (0,2),repeat=len(complete)):
            demand = {e for e,f in zip(complete,flags) if f}
            hardware = {e for e,f in zip(complete,flags) if f==2}
            expected = expected_small(n,demand,hardware)
            check_plan(n,demand,hardware,expected)
            counts[str(expected)] += 1
    large = 0
    for n in range(3,42):
        path = {(i,i+1) for i in range(n-1)}
        cycle = path | {(0,n-1)}
        for demand, hardware, size in [(path,path,7),(cycle,cycle,9 if n==3 else 7 if n%2==0 else 8),
                                       (cycle,cycle-{(0,1)},9)]:
            check_plan(n,demand,hardware,size)
            large += 1
    return {'status':'PASS','labeledSmallInputs':sum(counts.values()),'byMinimum':dict(counts),
            'pathAndCycleInputs':large,'localLowerCertificates':lower_certificates()}


if __name__ == '__main__':
    print(json.dumps(main(), indent=2))
