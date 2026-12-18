"""Exact feasibility and optimal settings up to nine Pauli readouts.

Input JSON contains sites, edges and optional hardware (default: all demand edges).
Number vertices from 0. A Bell entry [u,v,"YZX"] maps the axes X,Y,Z at u
to Y,Z,X at v. A dash in the ordinary string marks an endpoint in a Bell block.
"""

import argparse
import json
from functools import lru_cache
from itertools import combinations
from pathlib import Path

AXES = 'XYZ'


def parse_edges(n, pairs):
    edges = set()
    for pair in pairs:
        if len(pair) != 2 or any(type(x) is not int or not 0 <= x < n for x in pair):
            raise ValueError('Edges require two in-range integer vertices')
        u, v = sorted(pair)
        if u == v:
            raise ValueError('Demand and hardware graphs must be loopless')
        edges.add((u,v))
    return edges


def components(adj):
    unseen = set(range(len(adj)))
    while unseen:
        first = min(unseen)
        unseen.remove(first)
        vertices = [first]
        for u in vertices:
            for v in sorted(adj[u] & unseen):
                unseen.remove(v)
                vertices.append(v)
        yield vertices


def paths_and_cycles(adj):
    for comp in components(adj):
        if len(comp) == 1:
            continue
        ends = [v for v in comp if len(adj[v]) == 1]
        start = min(ends or comp)
        order = [start]
        prev, curr = None, start
        while len(order) < len(comp):
            nxt = min(v for v in adj[curr] if v != prev)
            order.append(nxt)
            prev, curr = curr, nxt
        if not ends:
            order.append(start)
        yield list(zip(order, order[1:])), not ends


def ordinary_settings(n):
    return [{'ordinary': axis*n, 'bell': []} for axis in AXES] if n else []


def short_plan(n, paths):
    longest = max(len(edges) for edges, _ in paths)
    odd = any(cyclic and len(edges)%2 for edges, cyclic in paths)
    count = 5 if odd else (2 if longest == 1 else 4)
    ordinary = [['X']*n for _ in range(count)]
    blocks = [[] for _ in range(count)]
    for edges, cyclic in paths:
        if cyclic and len(edges)%2:
            # A closed walk in the five-cycle, extended by backtracking steps.
            walk = [0,1,2,3,4] + [0,1]*((len(edges)-5)//2)
            slots = [(j,(j+2)%5) for j in walk]
        else:
            slots = [(2*(i%2), 2*(i%2)+1) for i in range(len(edges))]
        for endpoints, times in zip(edges, slots):
            u, v = sorted(endpoints)
            for row, permutation in zip(times, ('YZX','ZXY')):
                assert ordinary[row][u] != '-' and ordinary[row][v] != '-'
                ordinary[row][u] = ordinary[row][v] = '-'
                blocks[row].append([u,v,permutation])
    return ordinary_settings(n) + [{'ordinary': ''.join(a), 'bell': b} for a,b in zip(ordinary,blocks)]


@lru_cache(maxsize=1)
def partition_graph():
    triples = [sum(1 << j for j in part) for part in combinations(range(9),3)]
    partitions = sorted((a,b,511^a^b) for a in triples for b in triples
                        if a < b and not a & b and b < (511^a^b))
    words = [''.join(AXES[next(i for i, block in enumerate(p) if block >> r & 1)]
                     for r in range(9)) for p in partitions]
    neighbors = [sum(1 << j for j, q in enumerate(partitions) if all(x & y for x in p for y in q))
                 for p in partitions]
    return words, neighbors


def nine_columns(adj, comp):
    # A proper four-coloring has an immediate realization using the affine plane.
    colors = {}
    for u in sorted(comp, key=lambda v: (-len(adj[v]), v)):
        used = {colors[v] for v in adj[u] if v in colors}
        if len(used) == 4:
            break
        colors[u] = next(c for c in range(4) if c not in used)
    else:
        linear = [''.join(AXES[(a*x+b*y)%3] for x in range(3) for y in range(3))
                  for a,b in ((1,0),(0,1),(1,1),(1,2))]
        return {u:linear[c] for u,c in colors.items()}
    words, neighbors = partition_graph()
    unrestricted = (1 << len(words))-1
    first = max(comp, key=lambda u:len(adj[u]))
    second = max(adj[first], key=lambda u:len(adj[u]))
    domains = {u:unrestricted for u in comp}
    # Any ordered adjacent pair can be sent to this pair by permuting the nine rows.
    domains[first] = 1
    domains[second] = neighbors[0] & -neighbors[0]
    stack = [(domains,{})]
    while stack:
        possibles, assignment = stack.pop()
        if not possibles:
            return {u:words[v] for u,v in assignment.items()}
        u = min(possibles, key=lambda v:(possibles[v].bit_count(),-len(adj[v])))
        options = possibles[u]
        while options:
            bit = options & -options
            options ^= bit
            w = bit.bit_length()-1
            rest = possibles.copy()
            del rest[u]
            for v in adj[u]:
                if v in rest:
                    rest[v] &= neighbors[w]
                    if rest[v] == 0:
                        break
            else:
                stack.append((rest,{**assignment,u:w}))
    return None


def solve(n, demand, hardware=None):
    if type(n) is not int or n < 0:
        raise ValueError('Site count must be a nonnegative integer')
    demand = parse_edges(n, demand)
    hardware = demand if hardware is None else parse_edges(n, hardware)
    if not demand:
        rows = ordinary_settings(n)
        return {'minimumThroughNine':len(rows), 'settings':rows}
    adj = [set() for _ in range(n)]
    for u,v in demand:
        adj[u].add(v)
        adj[v].add(u)
    if demand <= hardware and max(map(len,adj)) <= 2:
        paths = list(paths_and_cycles(adj))
        if all(not cyclic or len(edges) != 3 for edges,cyclic in paths):
            rows = short_plan(n,paths)
            return {'minimumThroughNine':len(rows), 'settings':rows}
    columns = {}
    for comp in components(adj):
        partial = nine_columns(adj,comp)
        if partial is None:
            return {'minimumThroughNine':None, 'lowerBound':10, 'settings':None}
        columns.update(partial)
    rows = [{'ordinary':''.join(columns[u][i] for u in range(n)), 'bell':[]} for i in range(9)]
    return {'minimumThroughNine':9, 'settings':rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    args = parser.parse_args()
    try:
        data = json.loads(args.input.read_text(encoding='utf-8-sig'))
        result = solve(data['sites'],data['edges'],data.get('hardware'))
    except (KeyError, TypeError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))
