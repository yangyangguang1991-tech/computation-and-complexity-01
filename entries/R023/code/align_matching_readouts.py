"""Align a matching of Pauli XZ/ZX readouts in one row, using only the standard library.

Input JSON: {"k": 6, "groups": [[xMask, bellMask], ...]}. A zero bellMask denotes
one ordinary site. A one-bit bellMask denotes two copies of xMask paired in
that row. Bit 0 is row 1. All other bits denote Z. Output uses the same format.
Usage: python align_matching_readouts.py input.json
       python align_matching_readouts.py --check
"""
from collections import deque
from itertools import combinations, product
import json
import random
import sys


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def layer(k, size):
    return [sum(1 << i for i in s) for s in combinations(range(k), size)]


def sites(groups):
    return len(groups) + sum(bool(bell) for _, bell in groups)


def validate(k, groups):
    full = (1 << k) - 1
    for x, bell in groups:
        if x <= 0 or bell < 0 or x | bell >= full or x & bell or bell.bit_count() > 1:
            raise ValueError('A group needs an X row, a Z row and at most one disjoint Bell row')
    for (x, r), (y, s) in combinations(groups, 2):
        if not (x & y and x & ~(y | s) and y & ~(x | r)):
            raise ValueError('Two different groups miss an XX or an ordered XZ observable')


def representatives(candidates):
    """A different available mask for each source, by augmenting paths."""
    owners = {}
    for source in candidates:
        waiting = deque([source])
        previous, via = {}, {}
        free = None
        while waiting and free is None:
            left = waiting.popleft()
            for dest in candidates[left]:
                if dest in previous:
                    continue
                previous[dest] = left
                if dest not in owners:
                    free = dest
                    break
                displaced = owners[dest]
                if displaced not in via:
                    via[displaced] = dest
                    waiting.append(displaced)
        assert free is not None
        while True:
            left = previous[free]
            owners[free] = left
            if left == source:
                break
            free = via[left]
    return list(owners)


def middle_layers(k, groups):
    d, full = k // 2, (1 << k) - 1
    for increasing, ranks in [(True, range(d)), (False, range(k, d + 1, -1))]:
        for rank in ranks:
            keep, reserved, ends = [], set(), []
            for x, bell in groups:
                top = x | bell
                end = x if increasing else top
                if end.bit_count() != rank:
                    keep.append((x, bell))
                    continue
                ends.append(end)
                if bell:
                    saved = top if increasing else x
                    keep.append((saved, 0))
                    reserved.add(saved)
            candidates = {}
            for end in ends:
                neighbors = (end ^ bit for bit in bits((full ^ end) if increasing else end))
                candidates[end] = [v for v in neighbors if v not in reserved]
            groups = keep + [(v, 0) for v in representatives(candidates)]
            validate(k, groups)
    return groups


def shadow(family):
    return {s ^ element for s in family for element in bits(s)}


def split_basis(family, last):
    # e_i = u_i + e_last over GF(2). Eliminate first on the component
    # containing e_last. Vanishing rows give the basis in the hyperplane.
    boundary_basis, kernel_basis = {}, {}
    for b in sorted(family):
        if b & last:
            boundary, inside = 1 << (b ^ last), 0
        else:
            boundary = sum(1 << face for face in shadow([b]))
            inside = 1 << b
        while boundary:
            pivot = boundary.bit_length() - 1
            if pivot not in boundary_basis:
                boundary_basis[pivot] = (boundary, inside)
                break
            left, right = boundary_basis[pivot]
            boundary ^= left
            inside ^= right
        if not boundary:
            while inside:
                pivot = inside.bit_length() - 1
                if pivot not in kernel_basis:
                    kernel_basis[pivot] = inside
                    break
                inside ^= kernel_basis[pivot]
            assert inside
    assert len(boundary_basis) + len(kernel_basis) == len(family)
    return set(boundary_basis), set(kernel_basis)


def align(k, groups):
    groups = [tuple(pair) for pair in groups]
    validate(k, groups)
    needed = sites(groups)
    old_pairs = sum(bool(r) for _, r in groups)
    if k < 3 or old_pairs == 0:
        return groups, {'oldPairs':old_pairs, 'newPairs':old_pairs}
    if k % 2:
        labels = layer(k, (k + 1) // 2)
        assert len(labels) >= needed
        answer = [(x, 0) for x in labels[:needed]]
        validate(k, answer)
        return answer, {'oldPairs':old_pairs, 'newPairs':0}
    full, d, last = (1 << k) - 1, k // 2, 1 << (k - 1)
    centered = middle_layers(k, groups)
    lows = [(full ^ x, r) for x, r in centered if x.bit_count() == d]
    family = {b for b, _ in lows}
    marked = sum(bool(r) for _, r in lows)
    g, j = split_basis(family, last)
    assert all(u & v for u in g for v in j)
    private = g - shadow(j)
    retained = set(sorted(private)[:marked])
    new_family = j | {last | v for v in g}
    saved = len(shadow(family)) - len(shadow(new_family))
    assert saved >= marked - len(retained)
    new_lows = [(full ^ b, last if (b & last and (b ^ last) in retained) else 0)
                for b in sorted(new_family)]
    answer = new_lows + [(s, 0) for s in layer(k, d + 1)
                         if all(s & low != low for low, _ in new_lows)]
    excess = sites(answer) - needed
    assert excess >= 0
    while excess:
        x, r = answer.pop()
        if r and excess == 1:
            answer.append((x, 0))
            excess = 0
        else:
            excess -= 1 + bool(r)
    validate(k, answer)
    assert sites(answer) == needed
    cost = sum(bool(r) for _, r in answer)
    assert cost <= old_pairs and all(r in (0, last) for _, r in answer)
    return answer, {'oldPairs':old_pairs, 'newPairs':cost, 'pairsAfterCentering':marked,
                    'markedRetainedBeforeTrimming':len(retained), 'shadowSpaceSaved':saved}


def checks():
    rng = random.Random(241119)
    trials, many_rows, up_down, lost_mark = 0, 0, 0, 0
    for k in (4, 5, 6, 8, 10):
        full = (1 << k) - 1
        pool = [(x, r) for r in [0] + list(bits(full)) for x in range(1, full)
                if not (r & x) and (r | x) != full]
        for _ in range(120):
            groups = []
            for x, r in rng.sample(pool, min(550, len(pool))):
                if all(x & y and x & ~(y | s) and y & ~(x | r) for y, s in groups):
                    groups.append((x, r))
            if not groups:
                continue
            aligned, info = align(k, groups)
            assert sites(aligned) == sites(groups)
            many_rows += len({r for _,r in groups if r}) >= 2
            if 'pairsAfterCentering' in info:
                up_down += info['pairsAfterCentering'] < info['oldPairs']
                lost_mark += info['markedRetainedBeforeTrimming'] < info['pairsAfterCentering']
            trials += 1
    assert many_rows and up_down
    # Exhaust every intersecting central-layer family on four and six rows.
    # Taking all available private faces is the strongest compensation check.
    exhaustive = {}
    for k in (4, 6):
        full, d, last = (1 << k) - 1, k // 2, 1 << (k - 1)
        alternatives = [(0, u, full ^ u) for u in layer(k, d) if u < (full ^ u)]
        count = compensated = dependencies = 0
        for choice in product(*alternatives):
            family = set(choice) - {0}
            incidence = {}
            for b in family:
                for t in shadow([b]):
                    incidence[t] = incidence.get(t, 0) + 1
            marked = sum(any(incidence[t] == 1 for t in shadow([b])) for b in family)
            g, j = split_basis(family, last)
            assert all(a & b for a in g for b in j)
            new = {u | last for u in g} | j
            lost = max(0, marked - len(g - shadow(j)))
            assert len(incidence) - len(shadow(new)) >= lost
            compensated += lost > 0
            dependencies += bool(j)
            count += 1
        assert count == 3 ** len(alternatives)
        exhaustive[k] = {'families':count, 'nontrivialKernel':dependencies,
                         'shadowCompensationNeeded':compensated}
    return {'status':'PASS', 'seed':241119, 'trials':trials, 'multipleBellRowsInInput':many_rows,
            'rankMovesTurnedPairsIntoSingles':up_down, 'algebraicStepNeededShadowCompensation':lost_mark,
            'centralFamilies':exhaustive}


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == '--check':
        print(json.dumps(checks(), indent=2))
    else:
        with open(sys.argv[1], encoding='utf-8') as stream:
            spec = json.load(stream)
        groups, info = align(spec['k'], spec['groups'])
        print(json.dumps({'k':spec['k'], 'groups':groups, 'audit':info}, indent=2))
