"""Exact two-edge check by orbit representatives and maximum clique search."""

import argparse
import json
from itertools import combinations


def maximum_intersecting(vertices, n):
    """Maximum clique in the intersection graph, with greedy coloring bounds."""
    adj = [sum(1 << j for j, y in enumerate(vertices) if x != y and x & y)
           for x in vertices]
    best = max((sum(bool(v & (1 << i)) for v in vertices) for i in range(n)), default=0)
    nodes = 0

    def expand(pool, size):
        nonlocal best, nodes
        nodes += 1
        order, bounds = [], []
        remaining = pool
        color = 0
        while remaining:
            color += 1
            available = remaining
            while available:
                bit = available & -available
                vertex = bit.bit_length()-1
                order.append(vertex)
                bounds.append(color)
                remaining ^= bit
                available &= remaining & ~adj[vertex]
        for vertex, bound in zip(reversed(order), reversed(bounds)):
            if size + bound <= best:
                return
            rest = pool & adj[vertex]
            if rest:
                expand(rest, size+1)
            else:
                best = max(best, size+1)
            pool ^= 1 << vertex

    expand((1 << len(vertices))-1, 0)
    return best, nodes


def exact_two(n, d):
    full = (1 << n)-1
    ground = [sum(1 << i for i in subset) for subset in combinations(range(n), d)]
    left = (1 << d)-1
    right = left << d
    outside = full ^ left ^ right
    candidates = [x for x in ground if x & left and x & right]

    def orbit(x, y):
        other = full ^ x ^ y
        return min(tuple((row & col).bit_count() for row in rows for col in cols)
                   for rows in ((left, right, outside), (right, left, outside))
                   for cols in ((x, y, other), (y, x, other)))

    reps = {}
    for x, y in combinations(candidates, 2):
        if not x & y:
            key = orbit(x, y)
            if key not in reps:
                reps[key] = [x, y, 0]
            reps[key][2] += 1
    result = []
    for key, (x, y, count) in sorted(reps.items()):
        pool = [v for v in candidates if v & x and v & y]
        alpha, nodes = maximum_intersecting(pool, n)
        result.append({'table': list(key), 'orbitSize': count, 'candidates': len(pool),
                       'independentMaximum': alpha, 'searchNodes': nodes})
    return {'n': n, 'd': d, 'exactTwo': max((v['independentMaximum']+4 for v in result),
                                             default=None), 'orbits': result}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, nargs='?', default=9)
    parser.add_argument('d', type=int, nargs='?', default=4)
    args = parser.parse_args()
    if args.d < 1 or args.n < 2*args.d:
        parser.error('Require n >= 2d and d >= 1')
    print(json.dumps(exact_two(args.n, args.d), indent=2))
