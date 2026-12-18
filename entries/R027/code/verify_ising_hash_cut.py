"""Cross-check the Ising hash theorem with all reduced row spaces over GF(2).

Run with Python 3.10+; no external modules. Output is deterministic JSON.
"""
import itertools
import json


def components(n, edges):
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for a, b in edges:
        parent[root(a)] = root(b)
    return tuple(root(i) for i in range(n))


def cut_formula(xs, edges):
    n = len(xs)
    c = len(set(components(n, [(a, b) for a, b, _ in edges])))
    cuts = [float("inf")] * (n - c + 1)
    for mask in range(1 << len(edges)):
        kept = [(a, b) for j, (a, b, _) in enumerate(edges) if not mask >> j & 1]
        extra = len(set(components(n, kept))) - c
        cost = sum(w for j, (_, _, w) in enumerate(edges) if mask >> j & 1)
        for t in range(extra + 1):
            cuts[t] = min(cuts[t], cost)
    prefix = [0, *itertools.accumulate(sorted(xs))]
    return [min(prefix[b - t] + cuts[t]
                for t in range(max(0, b - n), min(b, n - c) + 1))
            for b in range(2 * n - c + 1)]


def row_spaces(dim, rank):
    for pivots in itertools.combinations(range(dim), rank):
        free = [(i, j) for i, p in enumerate(pivots)
                for j in range(p + 1, dim) if j not in pivots]
        for bits in range(1 << len(free)):
            rows = [1 << p for p in pivots]
            for k, (i, j) in enumerate(free):
                if bits >> k & 1:
                    rows[i] |= 1 << j
            yield rows


def direct(xs, edges):
    n = len(xs)
    labels = components(n, [(a, b) for a, b, _ in edges])
    roots = set(labels)
    encoded = {}
    dim = n
    for vertex in range(n):
        if vertex not in roots:
            encoded[vertex] = 1 << dim
            dim += 1
    offsets = [(1 << i, w) for i, w in enumerate(xs)]
    offsets.extend((encoded.get(a, 0) ^ encoded.get(b, 0), w) for a, b, w in edges)
    costs = []
    count = 0
    for rank in range(dim + 1):
        best = sum(w for _, w in offsets)
        for rows in row_spaces(dim, rank):
            count += 1
            cost = sum(w for q, w in offsets
                       if any((q & row).bit_count() % 2 for row in rows))
            best = min(best, cost)
        costs.append(best)
    return costs, count


def main():
    cases = []
    for n in (1, 2, 3):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            for xs, ws in (([1] * n, [1] * len(pairs)),
                           ([i * i for i in range(n)], [(j + 2) % 4 for j in range(len(pairs))])):
                edges = [(a, b, ws[j]) for j, (a, b) in enumerate(pairs) if mask >> j & 1]
                cases.append((xs, edges))
    cases.extend([
        ([3] * 4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1)]),
        ([0, 2, 4, 9], [(0, 1, 8), (2, 3, 0)]),
        ([2, 5, 1, 7], [(a, b, 1 + (a + 2*b) % 5) for a, b in itertools.combinations(range(4), 2)]),
    ])
    spaces = rank_cases = 0
    cycle = None
    for xs, edges in cases:
        actual, count = direct(xs, edges)
        expected = cut_formula(xs, edges)
        if actual != expected:
            raise AssertionError((xs, edges, actual, expected))
        spaces += count
        rank_cases += len(actual)
        if xs == [3] * 4:
            cycle = actual
    if cycle != [0, 2, 3, 4, 7, 10, 13, 16]:
        raise AssertionError(cycle)
    print(json.dumps(dict(weighted_instances=len(cases), rank_instances=rank_cases,
                          full_rank_row_spaces=spaces, four_cycle_costs=cycle), indent=2))


if __name__ == "__main__":
    main()
