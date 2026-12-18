"""Independent exact verification for overlapping Pauli tomography. Python 3.10+.

Run in the evidence directory after generating anchor_critical.json (also supplied).
With --anchors, also verify all infinite-family anchor thresholds.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def partition(word):
    # Sort blocks according to their first row. The actual X/Y/Z names are irrelevant.
    groups = {}
    for row, symbol in enumerate(word):
        groups[symbol] = groups.get(symbol, 0) | 1 << row
    return tuple(groups.values())


def enumerate_partitions(n):
    row_ids = tuple(range(n))
    for size in range(3, n - 5):
        for tail in combinations(row_ids[1:], size - 1):
            a = 1 + sum(1 << j for j in tail)
            remaining = tuple(j for j in row_ids if not a >> j & 1)
            for size_b in range(3, len(remaining) - 2):
                for tail_b in combinations(remaining[1:], size_b - 1):
                    b = (1 << remaining[0]) + sum(1 << j for j in tail_b)
                    yield a, b, ((1 << n) - 1) ^ (a | b)


class Partitions:
    def __init__(self, n):
        self.n = n
        self.parts = list(enumerate_partitions(n))
        self.index = {p: i for i, p in enumerate(self.parts)}
        size = len(self.parts)
        self.full = (1 << size) - 1
        at = [[bytearray((size + 7) // 8) for _ in range(3)] for _ in range(n)]
        for i, part in enumerate(self.parts):
            for symbol, block in enumerate(part):
                for row in members(block):
                    at[row][symbol][i // 8] |= 1 << (i % 8)
        self.at = [[int.from_bytes(b, 'little') for b in at_row] for at_row in at]
        self.crossing = {}
        self.neighbours = {}
        self.anchor_pairs = []
        relabel = tuple(permutations(range(3)))
        used = set()
        for extra in combinations_with_replacement(range(9), n - 9):
            if extra in used:
                continue
            for left in relabel:
                for right in relabel:
                    used.add(tuple(sorted(3 * left[c // 3] + right[c % 3] for c in extra)))
            cells = (*range(9), *extra)
            a = self.index[partition([c // 3 for c in cells])]
            b = self.index[partition([c % 3 for c in cells])]
            self.anchor_pairs.append((a, b))

    def sees_all(self, block):
        if block not in self.crossing:
            available = self.full
            for symbol in range(3):
                present = 0
                for row in members(block):
                    present |= self.at[row][symbol]
                available &= present
            self.crossing[block] = available
        return self.crossing[block]

    def adjacent(self, v):
        if v not in self.neighbours:
            a, b, c = self.parts[v]
            self.neighbours[v] = self.sees_all(a) & self.sees_all(b) & self.sees_all(c)
        return self.neighbours[v]


@lru_cache(maxsize=None)
def space(rows):
    return Partitions(rows)


def feasible(graph, sc):
    n = len(graph)
    degree = [r.bit_count() for r in graph]
    edges = [(i, j) for i in range(n) for j in range(i) if graph[i] >> j & 1]
    a, b = max(edges, key=lambda e: (degree[e[0]] + degree[e[1]], (graph[e[0]] & graph[e[1]]).bit_count()))
    remaining = ((1 << n) - 1) ^ (1 << a | 1 << b)

    def extend(todo, dom):
        if not todo:
            return True
        v = min(members(todo), key=lambda j: (dom[j].bit_count(), -degree[j]))
        others = todo ^ (1 << v)
        neighbours = tuple(members(graph[v] & others))
        for x in members(dom[v]):
            allowed = sc.adjacent(x)
            nxt = dom.copy()
            for j in neighbours:
                nxt[j] &= allowed
                if not nxt[j]:
                    break
            else:
                if extend(others, nxt):
                    return True
        return False

    for x, y in sc.anchor_pairs:
        nx, ny = sc.adjacent(x), sc.adjacent(y)
        dom = [(nx if r >> a & 1 else sc.full) & (ny if r >> b & 1 else sc.full) for r in graph]
        if extend(remaining, dom):
            return True
    return False


def get_json(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8-sig'))


def graph_colourable(adj, k):
    # Independently branch on colour classes, with unused colours interchangeable.
    n = len(adj)
    assigned = [0] * n
    forbids = [[0] * (k + 1) for _ in adj]
    free = set(range(n))
    def visit(high):
        if not free:
            return True
        v = max(free, key=lambda i: (sum(x > 0 for x in forbids[i]), len(adj[i]), -i))
        available = [c for c in range(1, min(k, high + 1) + 1) if not forbids[v][c]]
        free.remove(v)
        for c in available:
            assigned[v] = c
            for w in adj[v]:
                forbids[w][c] += 1
            if visit(max(high, c)):
                return True
            for w in adj[v]:
                forbids[w][c] -= 1
            assigned[v] = 0
        free.add(v)
        return False
    return visit(0)


def witness():
    d = get_json('anchor_witness.json')
    cols = d['columns']
    edges = {tuple(sorted(edge)) for edge in d['edges']}
    derived = {tuple(sorted((d['chain'][0], d['chain'][-1])))}
    for i, t in enumerate(d['triangles']):
        derived.update(combinations(t, 2))
        for u in d['chain'][i:i+2]:
            derived.update(tuple(sorted((u, v))) for v in t)
    assert len(cols) == 11 and len(edges) == 26 and edges == derived
    assert d['settings'] == [''.join('XYZ'[int(col[i])] for col in cols) for i in range(10)]
    assert all(len({(cols[a][i], cols[b][i]) for i in range(10)}) == 9 for a, b in edges)
    colours = d['proper_five_colouring']
    assert len(set(colours)) == 5 and all(colours[a] != colours[b] for a, b in edges)
    graph = [sum(1 << b for b in range(11) if tuple(sorted((a, b))) in edges) for a in range(11)]
    assert not graph_colourable([tuple(members(row)) for row in graph], 4)
    assert not feasible(graph, space(9))
    return {'qubits': 11, 'demanded_pairs': 26, 'axis_pairs_covered': 234, 'settings': 10}


def local_graph(sc, pool):
    ids = list(members(pool))
    index = {v: j for j, v in enumerate(ids)}
    return [tuple(index[w] for w in members(pool & sc.adjacent(v))) for v in ids]


def graph_masks(adj):
    return [sum(1 << v for v in row) for row in adj]


def has_small_colouring(sc, pool, k):
    # Most four-anchor links have a handful of columns and admit a greedy colouring.
    vertices = sorted(members(pool), key=lambda v: -(pool & sc.adjacent(v)).bit_count())
    classes = [0] * k
    for v in vertices:
        for c in range(k):
            if not sc.adjacent(v) & classes[c]:
                classes[c] |= 1 << v
                break
        else:
            return graph_colourable(local_graph(sc, pool), k)
    return True


def check_anchors():
    checks = []
    for n, t, bound in ((9, 1, 3), (10, 2, 2), (11, 2, 3), (12, 4, 3)):
        sc = space(n)
        total = largest = 0
        def verify(pool):
            nonlocal total, largest
            total += 1
            largest = max(largest, pool.bit_count())
            assert has_small_colouring(sc, pool, bound), (n, t)
        if t == 1:
            verify(sc.adjacent(sc.anchor_pairs[0][0]))
        else:
            for a, b in sc.anchor_pairs:
                both = sc.adjacent(a) & sc.adjacent(b)
                if t == 2:
                    verify(both)
                else:
                    for c in members(both):
                        link = both & sc.adjacent(c)
                        for d in members(link >> (c + 1)):
                            verify(link & sc.adjacent(c + 1 + d))
        checks.append({'rows': n, 'anchors': t, 'residual_colours': bound,
                       'tested_links': total, 'largest_link': largest})
    failing = []
    for n, anchors, colours in ((10, ['0001112220'], 3), (11, ['00011122200'], 4),
                                (12, ['000111222012','012012012012','001201110222'], 4)):
        sc = space(n)
        selected = [sc.index[partition(w)] for w in anchors]
        pool = sc.full
        for i, a in enumerate(selected):
            assert all(sc.adjacent(a) >> b & 1 for b in selected[:i])
            pool &= sc.adjacent(a)
        if n == 10:
            compact = get_json('anchor_single_anchor.json')['words']
            ids = [sc.index[partition(w)] for w in compact]
            subset = sum(1 << v for v in ids)
            assert len(set(ids)) == 13 and subset & pool == subset
            pool = subset
        assert not graph_colourable(local_graph(sc, pool), colours)
        failing.append({'rows':n, 'anchors':len(anchors), 'link_subgraph':pool.bit_count(), 'colours_excluded':colours})
    return {'sufficiency':checks, 'sharpness':failing}


def main():
    if '--anchors' in sys.argv:
        print(json.dumps(check_anchors(), indent=2))
        return
    data = get_json('anchor_critical.json')
    assert data['unlabelledParentCounts'] == [1,1,2,4,11,34,156,1044,12346,274668]
    expected = {7:{5:1}, 8:{5:2,6:1}, 9:{5:21,6:2,7:1}, 10:{5:162,6:22,7:2,8:1}}
    threshold = {5:10, 6:11, 7:11, 8:12}
    seen = {}
    for item in data['critical']:
        g, k = item['graph'], item['k']
        seen.setdefault(len(g), Counter())[k] += 1
        assert not feasible(g, space(threshold[k])), (len(g), k, g)
    assert seen == expected
    print(json.dumps({'small_critical_graphs':seen, 'total':len(data['critical']), 'witness':witness()}, indent=2))


if __name__ == '__main__':
    main()
