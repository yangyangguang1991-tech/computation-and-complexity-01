"""Construct an optimal two-site schedule or exhibit an obstructing odd cycle.

python horizon_bipartite.py --layout graph.json
The input has integer `vertices` and undirected `edges` with zero-based endpoints.
Without arguments the program cross-checks the construction on all graphs up
to five vertices, and the assignment count by enumeration up to four vertices.
"""

import argparse
from collections import deque
from itertools import combinations, product
import json
from pathlib import Path


def odd_cycle(u, v, parent):
    first = []
    while u != -1:
        first.append(u)
        u = parent[u]
    ancestors = set(first)
    second = []
    while v not in ancestors:
        second.append(v)
        v = parent[v]
    return first[:first.index(v)+1] + second[::-1] + [first[0]]


def schedule(n, edges):
    if type(n) is not int or n < 0:
        raise ValueError("vertices must be a nonnegative integer")
    graph = [[] for _ in range(n)]
    seen = set()
    for edge in edges:
        if not isinstance(edge,(tuple,list)) or len(edge) != 2:
            raise ValueError("each edge must have two endpoints")
        u,v = edge
        if not all(type(x) is int and 0 <= x < n for x in edge) or u == v:
            raise ValueError("an edge must have distinct vertices in range")
        key = (min(u,v),max(u,v))
        if key in seen:
            raise ValueError("duplicate undirected edge")
        seen.add(key)
        graph[u].append(v)
        graph[v].append(u)
    side, parent = [-1]*n, [-1]*n
    factors = []
    for u in range(n):
        if side[u] != -1 or not graph[u]:
            continue
        sizes = [1,0]
        side[u] = 0
        queue = deque([u])
        while queue:
            v = queue.popleft()
            for w in graph[v]:
                if side[w] == -1:
                    side[w] = 1-side[v]
                    sizes[side[w]] += 1
                    parent[w] = v
                    queue.append(w)
                elif side[w] == side[v]:
                    return dict(status="odd_cycle", cycle=odd_cycle(v,w,parent))
        factors.append(sizes)
    # Entries give integer weights on holding, advancing, and reversing.
    rules = [None if v == -1 else [0,2,0] if v == 0 else [1,1,0] for v in side]
    return dict(status="optimal" if seen else "no_two_site_targets", denominator=2,
                weights=rules, component_side_sizes=factors)


def check():
    graph_count = odd_count = exact_counts = 0
    for n in range(6):
        pairs = list(combinations(range(n),2))
        for mask in range(1 << len(pairs)):
            edges = [edge for i,edge in enumerate(pairs) if (mask >> i) & 1]
            plan = schedule(n,edges)
            valid = any(all(p[u] != p[v] for u,v in edges) for p in product(range(2),repeat=n))
            assert valid == (plan["status"] != "odd_cycle")
            if not valid:
                cycle = plan["cycle"]
                assert cycle[0] == cycle[-1] and (len(cycle)-1)%2 == 1
                assert len(set(cycle[:-1])) == len(cycle)-1
                assert all(tuple(sorted((u,v))) in edges for u,v in zip(cycle,cycle[1:]))
                odd_count += 1
            else:
                rules = plan["weights"]
                assert all({tuple(rules[u]),tuple(rules[v])} == {(0,2,0),(1,1,0)} for u,v in edges)
                if n <= 4:
                    active = sorted({w for e in edges for w in e})
                    pos = {v:i for i,v in enumerate(active)}
                    brute = sum(all((v[pos[u]] < 2) != (v[pos[w]] < 2) for u,w in edges)
                                for v in product(range(5),repeat=len(active)))
                    ways = 1
                    for a,b in plan["component_side_sizes"]:
                        ways *= 2**a * 3**b + 3**a * 2**b
                    assert brute == ways
                    exact_counts += 1
            graph_count += 1
    return dict(graphs_checked=graph_count, odd_cycle_witnesses=odd_count,
                optimal_counts_independently_enumerated=exact_counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layout",type=Path)
    args = parser.parse_args()
    if args.layout:
        data = json.loads(args.layout.read_text(encoding="utf-8-sig"))
        result = schedule(data["vertices"],data["edges"])
    else:
        result = check()
    print(json.dumps(result,indent=2))
