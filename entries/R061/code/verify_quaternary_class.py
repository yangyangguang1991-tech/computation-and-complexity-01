"""Independent exhaustive rank-preservation tests over F_4 and F_9."""
from math import comb
from itertools import combinations
import json
assert __debug__

def audit(q):
    Q=q*q
    # Extension with z**2+z+1=0 for q=2 and z**2+1=0 for q=3.
    def mult(a,b):
        y,x=divmod(a,q);v,u=divmod(b,q)
        return ((x*u-y*v)%q)+q*((x*v+y*u-y*v*(q==2))%q)
    def add(a,b):return (a%q+b%q)%q+q*((a//q+b//q)%q)
    def scale(w,a):return mult(w%Q,a)+Q*mult(w//Q,a)
    def plus(w,v):return add(w%Q,v%Q)+Q*add(w//Q,v//Q)
    def span(w,v):
        return frozenset(plus(scale(w,a),scale(v,b)) for a in range(q) for b in range(q) if a or b)
    planes=sorted({p for w,v in combinations(range(1,Q*Q),2)
                   if len(p:=span(w,v))==Q-1 and 0 not in p},key=sorted)
    assert len(planes)==(q*q+1)*(q*q+q+1)
    special={frozenset(scale(w,a) for a in range(1,Q)) for w in range(1,Q*Q)}
    assert len(special)==Q+1 and special<=set(planes)
    required=[p for p in planes if p not in special]
    # For each possible kernel, record exactly which Q-independent pairs
    # stay independent. Each bit groups all q-bases of the same q-plane.
    hits=[sum(1<<j for j,P in enumerate(required) if P.isdisjoint(K)) for K in planes]
    goal=(1<<len(required))-1
    found=set()
    for i,j,k in combinations(range(len(planes)),3):
        if (hits[i]|hits[j]|hits[k])==goal:found.add((i,j,k))
    # Separately construct the classified systems as orbits of scalar translates.
    idx={p:i for i,p in enumerate(planes)}
    predicted=set()
    for K in required:
        orbit=sorted({idx[frozenset(scale(w,a) for w in K)] for a in range(1,Q)})
        assert len(orbit)==q+1
        predicted.update(combinations(orbit,3))
    assert found==predicted
    return dict(q=q,Q=Q,all_kernels=len(planes),required_planes=len(required),
                triples=comb(len(planes),3),feasible=len(found),classified=len(predicted))
if __name__=="__main__":
    print(json.dumps(dict(status='ok',m=2,s=2,cases=[audit(q) for q in (2,3)]),indent=2))
