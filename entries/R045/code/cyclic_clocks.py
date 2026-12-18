"""Six-setting asynchronous clocks for four-site targets. Python 3.10+."""
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json
import sys


# The two cyclic ternary components are checked as permutations on their fibers.
A_TERNARY = "000002210212121211001122011221111102101012022110010120112220021020200100222201202"
B_TERNARY = "220010221200001121102011112202010122"
B_INCREMENT = "000111001101111000011010011000010000111000110010000011101101110110101011"
STAR_ROWS = [[2,0,1,5,3,4],[3,4,5,1,0,2],[5,3,4,0,2,1],[4,5,0,2,1,3]]


def six_cubed():
    """Expand four reordered two-step difference paths at the vertex zero."""
    q = 6
    omitted = {(0,a) for a in range(2,6)} | {(a,0) for a in range(2,6)}
    outgoing = [[v for v in range(q) if (u,v) not in omitted] for u in range(q)]
    stack, backward = [0], []
    while stack:
        u = stack[-1]
        if outgoing[u]:
            stack.append(outgoing[u].pop())
        else:
            backward.append(stack.pop())
    tour = list(reversed(backward))
    assert len(tour)==29 and tour[0]==tour[-1]==0
    word, x = [],0
    for _ in range(q):
        for perm in STAR_ROWS:
            word.extend((x,x))
            x = perm[x]
        for u,v in zip(tour,tour[1:]):
            word.append(x)
            x = (x+u)%q
    assert x==0
    return word


def clocks():
    first=list(map(int,A_TERNARY))
    second=list(map(int,B_TERNARY))
    z=list(map(int,B_INCREMENT))
    binary=[]
    bit=0
    for t in range(144):
        binary.append(bit)
        bit ^= z[t%72]
    assert bit==0
    return {
        "A":[((t%2)^int(t%3==2))+2*first[t%81] for t in range(162)],
        "B":[binary[t]+2*second[t%36] for t in range(144)],
        "C":six_cubed(),
        "D":[(t//2%2)+2*(t%3) for t in range(12)],
    }


def least_history(w):
    for k in range(1,len(w)+1):
        if len({tuple(w[(i+j)%len(w)] for j in range(k)) for i in range(len(w))})==len(w):
            return k
    raise ValueError("a repeated orbit was supplied")


def crt(a,m,b,n):
    """Intersect two compatible congruences, including non-coprime moduli."""
    g=gcd(m,n)
    if (b-a)%g:
        raise ValueError("incompatible congruences")
    period=lcm(m,n)
    factor=((b-a)//g*pow(m//g,-1,n//g))%(n//g) if n!=g else 0
    return (a+m*factor)%period,period


# (role, component, old local modulus, new local modulus)
TESTS=(("D","trit",1,3),("A","bit",3,6),("D","bit",2,4),
       ("B","trit",12,36),("C","whole",36,216),("B","bit",72,144),
       ("A","trit",27,81))


def component(y,part):
    if part=="bit":
        return y%2
    if part=="trit":
        return y//2
    return y


def find_time(words,phases,requested):
    current,modulus=0,1
    for role,part,old,new in TESTS:
        assert modulus%old==0
        values=words[role]
        off=phases[role]
        k=component(requested[role],part)
        choices=[t for t in range(current%old,new,old)
                 if component(values[(t+off)%len(values)],part)==k]
        if len(choices)!=1:
            raise ValueError("required fiber is not a permutation")
        current,modulus=crt(current,modulus,choices[0],new)
    assert modulus==1296
    return current


def color(memory, edges):
    if any(type(k) is not int or not 0<=k<=3 for k in memory):
        raise ValueError("this exact solver accepts per-site limits zero through three")
    n=len(memory)
    active=set()
    nbr=[set() for _ in memory]
    for e in edges:
        if len(e)!=4 or len(set(e))!=4 or any(type(v) is not int or not 0<=v<n for v in e):
            raise ValueError("each edge must contain four distinct valid site indices")
        active.update(e)
        for u,v in combinations(e,2):
            nbr[u].add(v)
            nbr[v].add(u)
    if any(memory[v]<2 for v in active):
        return None
    stack=[[None]*n]
    while stack:
        trial=stack.pop()
        pending=[v for v in active if trial[v] is None]
        if not pending:
            return trial
        choices={v:[c for c in ("D" if memory[v]==2 else "ABCD") if
                    all(trial[j]!=c for j in nbr[v])] for v in pending}
        v=min(pending,key=lambda u:(len(choices[u]),-len(nbr[u]),u))
        for c in reversed(choices[v]):
            nxt=trial.copy()
            nxt[v]=c
            stack.append(nxt)
    return None


def solve(data):
    mem,edges=data['memory'],data['edges']
    roles=color(mem,edges)
    if roles is None:
        return {"feasible":False}
    result={"feasible":True,"deadline":1296 if edges else 0,"roles":roles}
    if "time" not in data and "query" not in data:
        return result
    phases=data['phases']
    if len(phases)!=len(roles) or any(type(t) is not int for t in phases):
        raise ValueError("one integer phase is required per site")
    words=clocks()
    if "time" in data:
        t=data['time']
        if type(t) is not int:
            raise ValueError("time must be an integer")
        result["settings"]=[words[c][(t+h)%len(words[c])] if c else None for c,h in zip(roles,phases)]
    if "query" in data:
        req=data['query']
        ei=req['edge']
        ys=req['settings']
        if type(ei) is not int or not 0<=ei<len(edges) or len(ys)!=4 or any(type(y) is not int or not 0<=y<6 for y in ys):
            raise ValueError("invalid target edge or settings")
        e=edges[ei]
        result["time_mod_deadline"]=find_time(words,{roles[v]:phases[v] for v in e},
                                              {roles[v]:y for v,y in zip(e,ys)})
    return result


if __name__=="__main__":
    if len(sys.argv)>1:
        result=solve(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig")))
    else:
        words=clocks()
        result={"words":words,"periods":{c:len(w) for c,w in words.items()},
                "minimum_histories":{c:least_history(w) for c,w in words.items()},"fibers":TESTS}
    print(json.dumps(result,sort_keys=True,indent=2))
