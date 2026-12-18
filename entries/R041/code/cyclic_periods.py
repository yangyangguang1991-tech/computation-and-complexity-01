"""Exact finite-state budgets for independent shortest-window measurement schedules.

Input: alphabets per site, a hyperedge list, and optional positive integer state budgets.
Integers and role indices in the JSON examples are zero-based where appropriate.
Only the Python standard library is required.
"""
from itertools import combinations, product
from math import prod
from pathlib import Path
import json
import sys


def factors(n):
    result={}
    p=2
    while p*p<=n:
        while n%p==0:
            result[p]=result.get(p,0)+1
            n//=p
        p=3 if p==2 else p+2
    if n>1:
        result[n]=1
    return result


def period(bands):
    return prod(p**max(levels) for p,levels in bands.items() if levels)


def model(alphabets,edges,budgets=None):
    n=len(alphabets)
    if any(type(q) is not int or q<1 for q in alphabets):
        raise ValueError("all alphabet sizes must be positive integers")
    if budgets is not None and (len(budgets)!=n or any(type(s) is not int or s<1 for s in budgets)):
        raise ValueError("one positive state budget is required per site")
    fac=[factors(q) for q in alphabets]
    incident=[[] for _ in range(n)]
    neighbours=[set() for _ in range(n)]
    limits=[]
    for i,e in enumerate(edges):
        if any(type(v) is not int or not 0<=v<n for v in e) or len(set(e))!=len(e):
            raise ValueError("invalid vertex or repeated site in target")
        sums={}
        for v in e:
            incident[v].append(i)
            neighbours[v].update(u for u in e if u!=v)
            for p,a in fac[v].items():
                sums[p]=sums.get(p,0)+a
        limits.append(sums)
    domains=[]
    for v in range(n):
        if not incident[v]:
            domains.append([{}])
            continue
        primes=sorted(fac[v])
        choices=[list(combinations(range(1,1+min(limits[i][p] for i in incident[v])),fac[v][p])) for p in primes]
        allowed=[]
        for row in product(*choices):
            candidate=dict(zip(primes,row))
            if budgets is None or period(candidate)<=budgets[v]:
                allowed.append(candidate)
        allowed.sort(key=lambda x:(period(x),tuple(x.values())))
        domains.append(allowed)
    return domains,neighbours,[prod(alphabets[v] for v in e) for e in edges]


def compatible(a,b):
    return all(not set(levels).intersection(b.get(p,())) for p,levels in a.items())


def search(domains,neighbours):
    stack=[[None]*len(domains)]
    while stack:
        state=stack.pop()
        pending=[v for v,band in enumerate(state) if band is None]
        if not pending:
            return state
        def allowed(v):
            return [a for a in domains[v] if all(state[u] is None or compatible(a,state[u]) for u in neighbours[v])]
        candidates={v:allowed(v) for v in pending}
        v=min(pending,key=lambda i:(len(candidates[i]),-len(neighbours[i]),i))
        for a in reversed(candidates[v]):
            new=state.copy()
            new[v]=a
            stack.append(new)
    return None


def setting(t,band):
    value=0
    for p,levels in sorted(band.items()):
        for j in levels:
            value=p*value+(t//p**(j-1))%p
    return value


def solve(data):
    q,edges=data['alphabets'],data['edges']
    domains,adj,deadlines=model(q,edges,data.get('states'))
    bands=search(domains,adj)
    if bands is None:
        return {"feasible":False}
    result={"feasible":True,"levels":bands,"periods":[period(a) for a in bands],"deadlines":deadlines}
    if 'time' in data:
        t=data['time']
        h=data['phases']
        if type(t) is not int or len(h)!=len(q) or any(type(a) is not int for a in h):
            raise ValueError("time and all phases must be integers")
        active={v for e in edges for v in e}
        result['settings']=[setting(t+s,a) if v in active else None for v,(s,a) in enumerate(zip(h,bands))]
    return result


def opposite(first,second,r):
    # Inputs are the two coprime prime-power factors of one common alphabet.
    if any(type(u) is not int or u<2 or len(factors(u))!=1 for u in (first,second)):
        raise ValueError("supply two prime powers")
    if set(factors(first)).intersection(factors(second)) or type(r) is not int or r<1:
        raise ValueError("prime bases must differ and locality must be positive")
    return [first**d*second**(r+1-d) for d in range(1,r+1)]


def examples():
    small={"alphabets":[2,3,2,1,5],"edges":[[0,1],[0,2],[2,3]],
           "states":[4,3,4,1,1]}
    # Site 2 must run at period 2 for its single nontrivial factor in the third edge.
    good={"alphabets":[2,3,2,1,5],"edges":[[0,1],[0,2],[1,3]],
          "states":[2,3,4,1,1],"time":20261211,"phases":[0,2,3,0,1]}
    return {"six_settings":{str(r):opposite(2,3,r) for r in range(1,10)},
            "mixed_deadlines":solve(good),"incompatible_deadlines":solve(small)}


if __name__=="__main__":
    out=solve(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig'))) if len(sys.argv)>1 else examples()
    print(json.dumps(out,sort_keys=True,indent=2))
