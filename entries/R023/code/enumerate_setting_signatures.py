"""Compute the exact frontier for disjoint Bell edges and ordinary sites.

python enumerate_setting_signatures.py 6 [--mixed] emits optimal witnesses.
python enumerate_setting_signatures.py --check verifies both six-row frontiers.
"""
import json
import sys
from functools import lru_cache


def signature(k, x, bell):
    return (x, ((1 << k) - 1) ^ (x | bell), bell)


def compatible(p, q):
    return bool((p[0] & q[0]) and (p[0] & q[1]) and (q[0] & p[1]))


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def solve(k, multiple=False, max_pairs=None):
    full = (1 << k) - 1
    normal = [signature(k, x, 0) for x in range(1, full)]
    bell_rows = [1 << i for i in range(k)] if multiple else [1 << (k-1)]
    pairs = [signature(k, x, row) for row in bell_rows for x in range(1, full)
             if not x & row and (x | row) != full]
    normal_neighbors = [sum(1 << j for j, q in enumerate(normal) if compatible(p, q)) for p in normal]
    pair_normals = [sum(1 << j for j, q in enumerate(normal) if compatible(p, q)) for p in pairs]
    pair_neighbors = [sum(1 << j for j, q in enumerate(pairs) if compatible(p, q)) for p in pairs]

    @lru_cache(None)
    def singles(mask):
        if not mask:
            return ()
        v = min(indices(mask), key=lambda i:(mask & normal_neighbors[i]).bit_count())
        adjacent = mask & normal_neighbors[v]
        # The chosen vertex has minimum degree. If it sees everyone, so do all.
        if adjacent.bit_count() + 1 == mask.bit_count():
            return tuple(indices(mask))
        chosen = (v, *singles(adjacent))
        skipped = singles(mask ^ (1 << v))
        return chosen if len(chosen) >= len(skipped) else skipped

    result = {}
    counts = {}
    def extend(pool, normal_pool, chosen):
        m = len(chosen)
        counts[m] = counts.get(m, 0) + 1
        s = singles(normal_pool)
        value = 2*m + len(s)
        if m not in result or result[m]['sites'] < value:
            result[m] = {'sites':value, 'pairs':[pairs[i] for i in chosen],
                         'ordinary':[normal[i] for i in s]}
        if m == max_pairs:
            return
        while pool:
            bit = pool & -pool
            i = bit.bit_length() - 1
            pool ^= bit
            extend(pool & pair_neighbors[i], normal_pool & pair_normals[i], chosen+(i,))

    extend((1 << len(pairs))-1, (1 << len(normal))-1, ())
    return {'k':k, 'mixedRows':multiple, 'exactPairs':result, 'visited':counts,
            'ordinarySubproblems':singles.cache_info().misses}

def checks():
    expected = [15, 14, 14, 15, 15, 16, 17, 17, 18, 19, 20]
    summary = {}
    for name, mixed in [('common', False), ('mixed', True)]:
        run = solve(6, mixed)
        records = run['exactPairs']
        assert sorted(records) == list(range(len(expected)))
        frontier = [records[m]['sites'] for m in sorted(records)]
        assert frontier == expected
        for m, record in records.items():
            labels = record['pairs'] + record['ordinary']
            assert all(compatible(u, v) for i, u in enumerate(labels) for v in labels[:i])
            assert len(record['pairs']) == m and len(labels) + m == record['sites']
        summary[name] = {'exactPairs':frontier, 'visitedByPairs':run['visited'],
                         'ordinarySubproblems':run['ordinarySubproblems']}
    return {'status':'PASS', 'k':6, 'runs':summary}


if __name__ == '__main__':
    if sys.argv[1:] == ['--check']:
        print(json.dumps(checks(), indent=2))
    else:
        args = [a for a in sys.argv[1:] if a != '--mixed']
        print(json.dumps(solve(int(args[0]) if args else 6, '--mixed' in sys.argv), indent=2))
