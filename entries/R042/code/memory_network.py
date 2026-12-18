"""Assign prime-alphabet clocks to a target hypergraph and find a requested setting."""
from itertools import combinations, product
from pathlib import Path
import json
import sys

from word_clocks import prime_check
from word_assign import solve as solve_two_body
from memory_clocks import clock, minimum_memory


def assign(p, r, budgets, edges):
    n = len(budgets)
    if type(p) is not int or not prime_check(p) or type(r) is not int or r < 1:
        raise ValueError("p must be prime and r a positive integer")
    if any(type(k) is not int or k < 0 for k in budgets):
        raise ValueError("each budget must be a nonnegative integer")
    if r == 2:
        result = solve_two_body({"q":p,"r":2,"n":n,"edges":edges,"memory":budgets})
        return [x or 0 for x in result["levels"]] if result["feasible"] else None
    neighbours = [set() for _ in range(n)]
    active = set()
    for e in edges:
        if (len(e) != r or len(set(e)) != r or
                any(type(v) is not int or not 0 <= v < n for v in e)):
            raise ValueError("invalid uniform hyperedge")
        active.update(e)
        for u,v in combinations(e,2):
            neighbours[u].add(v)
            neighbours[v].add(u)
    costs = [minimum_memory(p,d) for d in range(1,r+1)]
    if any(budgets[v] < 1 for v in active):
        return None
    proposal = [0]*n
    if r == 1:
        for v in active:
            proposal[v] = 1
        return proposal
    domains = {v:{d for d,c in enumerate(costs,1) if c <= budgets[v]} for v in active}
    stack = [proposal]
    while stack:
        trial = stack.pop()
        unset = [v for v in active if not trial[v]]
        if not unset:
            return trial
        available = {v:domains[v]-{trial[u] for u in neighbours[v]} for v in unset}
        v = min(unset,key=lambda u:(len(available[u]),-len(neighbours[u]),u))
        for d in sorted(available[v],reverse=True):
            nxt = trial.copy()
            nxt[v] = d
            stack.append(nxt)
    return None


def setting_time(p, edge, requested, levels, words, phases):
    if (len(requested) != len(edge) or
            any(type(x) is not int or not 0 <= x < p for x in requested)):
        raise ValueError("supply one valid setting per site on the edge")
    residue, step = 0,1
    for vertex,which in sorted(zip(edge,requested),key=lambda pair:levels[pair[0]]):
        word = words[levels[vertex]]
        choices = [j for j in range(p) if word[(residue+j*step+phases[vertex])%len(word)] == which]
        if len(choices) != 1:
            raise ValueError("a level word lacks a permutation column")
        residue += step*choices[0]
        step *= p
    return residue


def solve(data):
    p,r = data['p'],data['r']
    budgets,edges = data['memory'],data['edges']
    levels = assign(p,r,budgets,edges)
    if levels is None:
        return {"feasible":False}
    result = {"feasible":True,"deadline":p**r if edges else 0,
              "levels":[x or None for x in levels]}
    if 'time' not in data and 'query' not in data:
        return result
    phases = data['phases']
    if len(phases) != len(levels) or any(type(k) is not int for k in phases):
        raise ValueError("supply an integer phase per site")
    words = {d:clock(p,d) for d in sorted(set(levels)) if d}
    if 'time' in data:
        t = data['time']
        if type(t) is not int:
            raise ValueError("time must be integral")
        result['settings'] = [words[d][(t+h)%len(words[d])] if d else None for d,h in zip(levels,phases)]
    if 'query' in data:
        request = data['query']
        index = request['edge']
        if type(index) is not int or not 0 <= index < len(edges):
            raise ValueError("invalid edge index")
        result['time_mod_deadline'] = setting_time(p,edges[index],request['settings'],levels,words,phases)
    return result


def verify():
    assert assign(3,1,[0,1,0],[[1]]) == [0,1,0]
    assert assign(3,1,[0],[[0]]) is None
    assert assign(3,2,[1,3,0],[[0,1]]) == [1,2,0]
    assert assign(3,2,[2,2],[[0,1]]) is None
    assert assign(3,2,[0,0],[]) == [0,0]
    counts = {}
    for p in (2,3,5,7):
        r = 3
        edges = [[0,1,2],[1,2,3]]
        costs = [minimum_memory(p,i) for i in range(1,r+1)]
        plans = [a for a in product(range(1,r+1),repeat=4)
                 if all(len({a[v] for v in e})==r for e in edges)]
        count = 0
        for k in product(range(5),repeat=4):
            brute = any(all(costs[d-1]<=v for d,v in zip(row,k)) for row in plans)
            assert (assign(p,r,k,edges) is not None) == brute
            count += 1
        counts[str(p)] = count
    checked = 0
    for p,r in ((3,5),(5,3),(2,4)):
        edge = list(range(r))
        levels = list(range(1,r+1))
        phases = [4,-9,17,300,121][:r]
        words = {d:clock(p,d) for d in levels}
        brute = {tuple(words[d][(t+s)%len(words[d])] for s,d in zip(phases,levels)):t for t in range(p**r)}
        assert len(brute)==p**r
        for row,t in brute.items():
            assert setting_time(p,edge,row,levels,words,phases)==t
            checked += 1
    return {"one_and_two_body_cases":5,"heterogeneous_graphs_by_prime":counts,"inverse_times":checked}


if __name__ == '__main__':
    data = solve(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig'))) if len(sys.argv)>1 else verify()
    print(json.dumps(data,sort_keys=True,indent=2))
