"""Verify the exact schedule length for every third power of a cycle.

Python 3.10+, standard library only. Verifies witnesses directly, then exhausts
all labelled choices of a third column after fixing an ordered edge for 10 rows.
"""
import json
from verify_anchor import feasible, get_json, members, space


def ring(n):
    return [sum(1 << j for j in range(n) if 0 < min((i-j) % n, (j-i) % n) <= 3)
            for i in range(n)]


def valid(cols, rows):
    n = len(cols)
    assert all(len(c) == rows and set(c) <= set('012') for c in cols)
    for i in range(n):
        for d in (1, 2, 3):
            assert len(set(zip(cols[i], cols[(i+d) % n]))) == 9


def advance(states, adjacent, reverse):
    result = set()
    mask = 4095
    for state in states:
        x, y, z = state >> 24, (state >> 12) & mask, state & mask
        candidates = adjacent[x] & adjacent[y] & adjacent[z]
        if reverse:
            tail = state >> 12
            while candidates:
                bit = candidates & -candidates
                result.add(((bit.bit_length() - 1) << 24) | tail)
                candidates ^= bit
        else:
            head = (state & ((1 << 24) - 1)) << 12
            while candidates:
                bit = candidates & -candidates
                result.add(head | (bit.bit_length() - 1))
                candidates ^= bit
    return result


def verify():
    witness = get_json('anchor_ring.json')
    valid(witness['columns'], 11)
    assert witness['settings'] == [''.join('XYZ'[int(s[i])] for s in witness['columns']) for i in range(11)]
    assert not feasible(ring(11), space(10))
    data = get_json('anchor_ring_thresholds.json')
    minima = data['minimum_length_by_residue_mod4']
    assert minima == [4, 29, 22, 27]
    for n in minima[1:]:
        cols = data['examples'][str(n)]
        assert len(cols) == n
        valid(cols, 10)
    sc = space(10)
    assert len(sc.parts) == 2100 and len(sc.anchor_pairs) == 1
    adjacent = [sc.adjacent(v) for v in range(len(sc.parts))]
    a, b = sc.anchor_pairs[0]
    thirds = list(members(adjacent[a] & adjacent[b]))
    forbidden = {n for n in range(8, max(minima)) if n < minima[n % 4]}
    counts = {n: 0 for n in sorted(forbidden)}
    max_half = (max(forbidden) + 1) // 2
    for c in thirds:
        start = (a << 24) | (b << 12) | c
        forward = backward = {start}
        for depth in range(1, max_half + 1):
            backward = advance(backward, adjacent, True)
            odd = 2 * depth - 1
            if odd in forbidden:
                assert forward.isdisjoint(backward), (c, odd)
                counts[odd] += 1
            forward = advance(forward, adjacent, False)
            even = 2 * depth
            if even in forbidden:
                assert forward.isdisjoint(backward), (c, even)
                counts[even] += 1
    assert len(thirds) == 12 and all(number == 12 for number in counts.values())
    return {'ring_eleven': {'chromatic':6, 'complete_template':12, 'optimal':11},
            'minimum_by_residue':minima, 'forbidden_lengths_n_ge_8':sorted(forbidden),
            'ordered_starting_triples_per_length':len(thirds), 'positive_lengths_checked':minima[1:]}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
