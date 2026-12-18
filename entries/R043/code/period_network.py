"""Exact six-setting, four-site feasibility at homogeneous limits or heterogeneous memory at most three."""
from itertools import combinations
from pathlib import Path
import json
import sys

from cyclic_clocks import clocks
from period_divisors import Certificate
from period_optimal import construction


def solve(data):
    memory,states,edges=data["memory"],data["states"],data["edges"]
    if (len(memory)!=len(states) or any(type(k) is not int or k<0 for k in memory)
            or any(type(s) is not int or s<1 for s in states)):
        raise ValueError("memory must be nonnegative, states positive, and their lengths equal")
    neighbors=[set() for _ in memory]
    active=set()
    for e in edges:
        if (len(e)!=4 or any(type(v) is not int or not 0<=v<len(memory) for v in e)
                or len(set(e))!=4):
            raise ValueError("each edge must contain four distinct valid sites")
        active.update(e)
        for a,b in combinations(e,2):
            neighbors[a].add(b)
            neighbors[b].add(a)
    if all(memory[v]<=3 for v in active):
        words=clocks()
        minima=(3,3,3,2)
        model="three-setting history"
    elif len({memory[v] for v in active})==1 and len({states[v] for v in active})==1:
        words=dict(zip("ABCD",construction(2,3,4)[0]))
        minima=(4,4,4,4)
        model="minimum total states"
    else:
        raise ValueError("exact solver accepts homogeneous caps or memory at most three on all active sites")
    allowed={v:[c for c,k in zip("ABCD",minima) if memory[v]>=k and states[v]>=len(words[c])]
             for v in active}
    stack=[[None]*len(memory)]
    while stack:
        roles=stack.pop()
        pending=sorted(v for v in active if roles[v] is None)
        if not pending:
            break
        choices={v:[c for c in allowed[v] if all(roles[u]!=c for u in neighbors[v])] for v in pending}
        v=min(pending,key=lambda j:(len(choices[j]),-len(neighbors[j]),j))
        for c in reversed(choices[v]):
            child=roles.copy()
            child[v]=c
            stack.append(child)
    else:
        return {"feasible":False}
    result={"feasible":True,"roles":roles,"construction":model,"deadline":1296 if active else 0}
    if "time" in data or "query" in data:
        phases=data["phases"]
        if len(phases)!=len(memory) or any(type(h) is not int for h in phases):
            raise ValueError("one integer phase per site is required")
    if "time" in data:
        t=data["time"]
        if type(t) is not int:
            raise ValueError("integer time required")
        result["settings"]=[words[c][(t+h)%len(words[c])] if c else None for c,h in zip(roles,phases)]
    if "query" in data:
        req=data["query"]
        ei=req["edge"]
        if type(ei) is not int or not 0<=ei<len(edges):
            raise ValueError("unknown edge")
        e=edges[ei]
        cert=Certificate([6]*4,[words[roles[v]] for v in e])
        t,trace=cert.decode([phases[v] for v in e],req["settings"])
        result.update(time_mod_deadline=t,trace=trace)
    return result


if __name__=="__main__":
    if len(sys.argv)>1:
        out=solve(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig")))
    else:
        fixture=Path(__file__).with_name("period_layout.json")
        out={"mixed":solve(json.loads(fixture.read_text(encoding="utf-8-sig")))}
        for k,s in ((3,216),(3,215),(4,162),(4,161),(2,1296)):
            out[f"k{k}_s{s}"]=solve({"memory":[k]*4,"states":[s]*4,"edges":[[0,1,2,3]]})
    print(json.dumps(out,sort_keys=True,indent=2))
