"""Independent exhaustive optimization on Kneser graphs. Uses no shadow bounds."""

import argparse
import json
from functools import lru_cache
from itertools import combinations


def profiles(n, d):
    members = [sum(1 << j for j in s) for s in combinations(range(n), d)]
    graph = [sum(1 << j for j, other in enumerate(members) if not (s & other))
             for s in members]
    all_vertices = (1 << len(members))-1

    def bits(mask):
        while mask:
            bit = mask & -mask
            yield bit.bit_length()-1
            mask ^= bit

    @lru_cache(maxsize=120_000)
    def solve(mask, independent):
        if not mask:
            return (0,)
        isolated, chosen, most = 0, -1, 0
        for vertex in bits(mask):
            degree = (graph[vertex] & mask).bit_count()
            if degree == 0:
                isolated |= 1 << vertex
            elif degree > most:
                most, chosen = degree, vertex
        if isolated:
            return tuple(x + isolated.bit_count() for x in solve(mask ^ isolated, independent))
        without = mask ^ (1 << chosen)
        neighbors = graph[chosen] & mask
        isolated_rest = without & ~neighbors
        best = list(solve(without, independent))

        def include(rest, taken, edges):
            for e, size in enumerate(solve(rest, independent), start=edges):
                if e == len(best):
                    best.append(taken + size)
                else:
                    best[e] = max(best[e], taken + size)

        include(isolated_rest, 1, 0)
        if not independent:
            for other in bits(neighbors):
                include(isolated_rest & ~graph[other], 2, 1)
        return tuple(best)

    if not members:
        return {'n': n, 'd': d, 'exact': [0], 'subproblems': 0}
    first = 0
    without_neighbors = all_vertices & ~((1 << first) | graph[first])
    best_independent = 1 + solve(without_neighbors, True)[0]
    exact = [best_independent]
    if graph[first]:
        partner = next(bits(graph[first]))
        residual = without_neighbors & ~graph[partner]
        exact.extend(2+x for x in solve(residual, False))
    computed = solve.cache_info().misses
    solve.cache_clear()
    return {'n': n, 'd': d, 'exact': exact, 'subproblems': computed}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters', nargs='*', help='individual n,d pairs')
    args = parser.parse_args()
    cases = [tuple(map(int, item.split(','))) for item in args.parameters]
    if not cases:
        cases = [(n, 2) for n in range(3, 10)] + [(n, 3) for n in range(5, 10)]
    print(json.dumps({'method': 'exact induced-subgraph recurrence',
                      'results': [profiles(n, d) for n, d in cases]}, indent=2))
