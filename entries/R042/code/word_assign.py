"""Decide heterogeneous memory feasibility in the instance classes classified in word."""
from collections import deque
from itertools import combinations, product
from pathlib import Path
import json
import sys


def costs(q,r):
    if r == 2:
        return [1,3 if q in (3,4) else 2]
    if q == 2:
        return [1,2,*range(4,r+2)]
    if q == 3 and r <= 4:
        return [1,3,4,4][:r]
    raise ValueError("exact budget solver supports any two-body instance, binary targets, and ternary locality up to four")


def solve(data):
    q,r,n = (data[k] for k in ('q','r','n'))
    if any(type(x) is not int for x in (q,r,n)) or q < 2 or r < 2 or n < 0:
        raise ValueError("invalid dimension")
    required = costs(q,r)
    budgets = data['memory']
    if len(budgets) != n or any(type(k) is not int or k < 0 for k in budgets):
        raise ValueError("provide one nonnegative memory budget per site")
    adjacency = [set() for _ in range(n)]
    for e in data['edges']:
        if len(e) != r or len(set(e)) != r or any(type(v) is not int or not 0 <= v < n for v in e):
            raise ValueError("invalid uniform edge")
        for u,v in combinations(e,2):
            adjacency[u].add(v)
            adjacency[v].add(u)
    active = {v for v in range(n) if adjacency[v]}
    if not active:
        return {"feasible":True,"deadline":0,"levels":[None]*n}
    impossible = {"feasible":False,"deadline":None}
    if any(budgets[v]==0 for v in active):
        return impossible
    level = [0] * n
    if r == 2:
        for start in sorted(active):
            if level[start]:
                continue
            level[start] = 1
            component = []
            todo = deque([start])
            while todo:
                u = todo.popleft()
                component.append(u)
                for v in adjacency[u]:
                    if level[v] == level[u]:
                        return impossible
                    if not level[v]:
                        level[v]=3-level[u]
                        todo.append(v)
            low = {level[v] for v in component if budgets[v] < required[1]}
            if low == {1,2}:
                return impossible
            if low == {2}:
                for v in component:
                    level[v]=3-level[v]
    else:
        domains = {v: {d for d,c in enumerate(required,1) if c <= budgets[v]} for v in active}
        stack = [level]
        while stack:
            proposal=stack.pop()
            pending=[v for v in active if proposal[v] == 0]
            if not pending:
                level=proposal
                break
            available={v:domains[v]-{proposal[u] for u in adjacency[v]} for v in pending}
            v=min(pending,key=lambda u:(len(available[u]),-len(adjacency[u]),u))
            for d in sorted(available[v],reverse=True):
                next_proposal=proposal.copy()
                next_proposal[v]=d
                stack.append(next_proposal)
        else:
            return impossible
    return {"feasible":True,"deadline":q**r,"levels":[d or None for d in level]}


def check():
    counts = {}
    for q in (2,3,4,5,8):
        n=4
        all_edges=list(combinations(range(n),2))
        tests=0
        threshold=costs(q,2)[1]
        for mask in range(1 << len(all_edges)):
            edges=[e for i,e in enumerate(all_edges) if mask >> i & 1]
            for budget in product((1,threshold),repeat=n):
                out=solve({"q":q,"r":2,"n":n,"edges":edges,"memory":budget})
                brute=any(all(d[u]!=d[v] and budget[u]>=([1,threshold][d[u]])
                              and budget[v]>=([1,threshold][d[v]]) for u,v in edges) for d in product((0,1),repeat=n))
                assert out['feasible'] == brute
                tests+=1
        counts[str(q)]=tests
    for q,c in ((2,[1,2,4]),(3,[1,3,4])):
        for budget in product(range(1,5),repeat=4):
            edges=[(0,1,2),(1,2,3)]
            out=solve({"q":q,"r":3,"n":4,"edges":edges,"memory":budget})
            brute=any(all(len({d[v] for v in e})==3 for e in edges) and
                      all(c[i]<=k for i,k in zip(d,budget)) for d in product(range(3),repeat=4))
            assert out['feasible']==brute
    return {"two_body_layouts_by_q":counts,"three_body_heterogeneous_layouts":512,
            "isolated_zero_memory":solve({"q":3,"r":2,"n":3,"edges":[[0,1]],"memory":[1,3,0]})}


if __name__ == "__main__":
    data=check() if len(sys.argv)==1 else solve(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig")))
    print(json.dumps(data,indent=2,sort_keys=True))

