"""Concentrate every paired readout into one row on the original hardware.

Usage: python -B concentrate_pauli_readouts.py plan.json [--row 1]
Input JSON: {"settings": [["X", "Z", ...], ...]}. An integer in a cell is a
zero-based physical partner index. Target row numbers on the command line are
one-based. Input and output coverage are checked for every requested Pauli word.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

from align_matching_readouts import align, validate as validate_groups


AXES = ('X', 'Z')


def inspect_plan(rows):
    if not rows:
        raise ValueError('At least one setting is required')
    n = len(rows[0])
    edges = []
    for c, row in enumerate(rows):
        if len(row) != n:
            raise ValueError('All settings must address the same physical sites')
        for i, cell in enumerate(row):
            if cell in AXES:
                continue
            if type(cell) is not int or not 0 <= cell < n or i == cell or row[cell] != i:
                raise ValueError(f'Invalid paired entry at row {c+1}, site {i}')
            if i < cell:
                edges.append((i, cell, c))
    for i in range(n):
        if any(not any(row[i] == axis for row in rows) for axis in AXES):
            raise ValueError(f'Missing single-site axis at {i}')
        for j in range(i):
            xx = any(row[i] == row[j] == 'X' for row in rows)
            joint = any(row[i] == j for row in rows)
            forward = joint or any(row[i] == 'X' and row[j] == 'Z' for row in rows)
            reverse = joint or any(row[i] == 'Z' and row[j] == 'X' for row in rows)
            if not (xx and forward and reverse):
                raise ValueError(f'Missing two-site word on sites {j}, {i}')
    return edges


def balance(rows, edges):
    n = len(rows[0])
    labels = [sum(1 << c for c,row in enumerate(rows) if row[i] == 'X') for i in range(n)]
    for _, v, c in edges:
        labels[v] |= 1 << c
    loads = [x.bit_count() for x in labels]
    flips = 0
    while True:
        changed = False
        for u,v,c in edges:
            bit = 1 << c
            light, heavy = (v,u) if labels[u] & bit else (u,v)
            if loads[heavy] < loads[light] + 2:
                continue
            labels[heavy] ^= bit
            labels[light] ^= bit
            loads[heavy] -= 1
            loads[light] += 1
            flips += 1
            changed = True
        if not changed:
            break
    assert all(x.bit_count() == w for x,w in zip(labels,loads))
    physical = set(edges)
    used = set()
    matching = []
    groups = []
    for u,v in combinations(range(n), 2):
        a,b = labels[u],labels[v]
        assert a != b
        if a & ~b and b & ~a:
            continue
        difference = a ^ b
        assert difference.bit_count() == 1
        c = difference.bit_length()-1
        assert (u,v,c) in physical and u not in used and v not in used
        used.update((u,v))
        matching.append((u,v))
        groups.append((a & b, difference))
    groups.extend((x,0) for i,x in enumerate(labels) if i not in used)
    validate_groups(len(rows),groups)
    return groups, matching, flips


def concentrate(rows, target_row=None):
    k = len(rows)
    edges = inspect_plan(rows)
    n = len(rows[0])
    target = k-1 if target_row is None else target_row-1
    if not 0 <= target < k:
        raise ValueError('Requested joint row must belong to the input settings')
    groups, matching, flips = balance(rows,edges)
    aligned, audit = align(k,groups)
    pairs = [(x,r) for x,r in aligned if r]
    singles = [x for x,r in aligned if not r]
    chosen = matching[:len(pairs)]
    reserved = {site for pair in chosen for site in pair}
    other = [i for i in range(n) if i not in reserved]
    assert len(chosen) == len(pairs) and len(other) == len(singles)
    result = [['Z']*n for _ in range(k)]
    for i,x in zip(other,singles):
        for c in range(k):
            result[c][i] = 'X' if x & (1 << c) else 'Z'
    for (u,v),(x,r) in zip(chosen,pairs):
        for c in range(k):
            if r == 1 << c:
                result[c][u],result[c][v] = v,u
            else:
                result[c][u] = result[c][v] = 'X' if x & (1 << c) else 'Z'
    joint_rows = {r.bit_length()-1 for _,r in pairs}
    assert len(joint_rows) <= 1
    if joint_rows:
        source = joint_rows.pop()
        result[source],result[target] = result[target],result[source]
    checked = inspect_plan(result)
    assert all(c == target for _,_,c in checked)
    assert {(u,v) for u,v,_ in checked} <= {(u,v) for u,v,_ in edges}
    return {'settings':result, 'audit':{
        'sites':n, 'settings':k, 'oldJointRows':len({c for _,_,c in edges}),
        'inputJointReadouts':len(edges), 'balancingFlips':flips,
        'matchingAfterBalancing':matching, 'remainingPhysicalEdges':chosen,
        'outputJointRows':len({c for _,_,c in checked}), 'alignment':audit}}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('plan', type=Path)
    parser.add_argument('--row', type=int, help='requested common row, one-based')
    args = parser.parse_args()
    with args.plan.open(encoding='utf-8') as stream:
        plan = json.load(stream)
    print(json.dumps(concentrate(plan['settings'],args.row),indent=2))
