"""Finite part of the upper bound, two separate enumeration routes."""
from pathlib import Path
from collections import Counter
from functools import reduce
from operator import xor
import json,hashlib

def by_holes(q,Z):
    # Low coordinates only. Occupancy masks are indexed by residue.
    V=[1,1,0]; P=[0,0,1]
    paths=set();cycles=set()
    def visit(a):
        i=len(a);j=i%3
        if i>=3:
            paths.add(a)
            if j==0 and i>=6 and (i!=6 or reduce(xor,a)):
                if a[-1] in Z and a[-2]^a[-1] in Z and not (P[1]>>a[-1]&1):
                    cycles.add(a)
        for z in Z:
            c=a[-2]^a[-1]^z
            p=c^a[-1]
            if (V[j]>>c)&1 or (P[(j+1)%3]>>p)&1:continue
            V[j]^=1<<c;P[(j+1)%3]^=1<<p
            visit(a+(c,))
            V[j]^=1<<c;P[(j+1)%3]^=1<<p
    visit((0,0))
    return paths,cycles

def direct(q,Z):
    # Integers encode full labels below the leading bit. Check all windows from scratch.
    paths=set();cycles=set()
    def ok(x,closed):
        a=x+x[:2] if closed else x
        v=[u^w for u,w in zip(a,a[1:])]
        if closed:v.pop()
        return len(set(x))==len(x) and len(set(v))==len(v) and all(
            u^v^w in Z for u,v,w in zip(a,a[1:],a[2:]))
    level=[(q,2*q)]
    while level:
        nxt=[]
        for x in level:
            for u in range(q):
                w=x+(q*(1+len(x)%3)+u,)
                if not ok(w,False):continue
                a=tuple(t%q for t in w)
                paths.add(a);nxt.append(w)
                if len(w)%3==0 and len(w)>3 and ok(w,True):
                    if len(w)>6 or reduce(xor,w)!=0:cycles.add(a)
        level=nxt
    return paths,cycles

def marks(q,paths,cycles):
    def inc(w,close):
        V=[0]*3;P=[0]*3
        for i,x in enumerate(w):
            V[i%3]|=1<<x
            if close or i:P[(i+1)%3]|=1<<(w[i-1]^x)
        return list(zip(V,P))
    def shift(m,t):return sum(1<<(x^t) for x in range(q) if (m>>x)&1)
    profiles={(shift(v,t),shift(p,t)) for w in cycles for v,p in inc(w,True) for t in range(q)}
    def fits(v,p):return any(not (v&u or p&b) for u,b in profiles)
    assert all(not fits(v,p) for v,p in profiles)
    hist=Counter(sum(v.bit_count()*((4 if q==4 else 2) if fits(v,p) else 1)
                     for v,p in inc(w,False)) for w in paths)
    return profiles,hist

def direct_marks(q,paths,cycles):
    def sets(w,closed):
        x=[(1+i%3)*q+t for i,t in enumerate(w)]
        wedges=[u^v for u,v in zip(x,x[1:]+(x[:1] if closed else []))]
        def part(A,j):return frozenset(v%q for v in A if v//q==j)
        return [(part(x,j),part(wedges,j)) for j in range(1,4)]
    def shift(A,t):return frozenset(x^t for x in A)
    C={(shift(A,t),shift(B,t)) for w in cycles for A,B in sets(w,True) for t in range(q)}
    for A,B in C:
        for V,P in C:assert (A&V) or (B&P)
    H=Counter()
    for w in paths:
        score=len(w)
        for V,P in sets(w,False):
            if any(A.isdisjoint(V) and B.isdisjoint(P) for A,B in C):
                score+=len(V)*(3 if q==4 else 1)
        H[score]+=1
    def mask(A):return sum(2**v for v in A)
    return {(mask(A),mask(B)) for A,B in C},H

def study(q,Z,L,B):
    p,c=by_holes(q,Z)
    assert (p,c)==direct(q,Z)
    C,H=marks(q,p,c)
    assert (C,H)==direct_marks(q,p,c)
    assert max(map(len,p))==L and max(H)==B
    count=lambda w:dict(sorted(Counter(map(len,w)).items()))
    digest=lambda w:hashlib.sha256(json.dumps(sorted(w)).encode()).hexdigest()
    data=dict(q=q,Z=Z,paths=count(p),cycles=count(c),profiles=len(C),max_score=max(H))
    print(data)
    data.update(occupancy=sorted(C),scores=dict(sorted(H.items())),path_sha=digest(p),cycle_sha=digest(c))
    return data
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    R=[study(*t) for t in [(1,[0],3,3),(2,[0,1],4,4),(4,[0,1,2],6,6),
                         (4,[0,1,2,3],9,12),(8,[0,1,2,4],14,16)]]
    Path(__file__).with_suffix('.json').write_text(json.dumps(R,indent=1)+'\n',encoding='utf8')
