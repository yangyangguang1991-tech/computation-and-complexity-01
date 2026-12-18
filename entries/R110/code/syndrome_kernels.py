"""Rebuild the penultimate binary checks of R105 and enumerate all terminal quotients."""
from pathlib import Path
from math import comb
from itertools import combinations
from fractions import Fraction
from collections import Counter
from hashlib import sha256
import json
import numpy as np
p=Path(__file__).resolve().parent
def project(C,r,g):
    q=g&-g
    def f(x):
        if x&q:x^=g
        if x>>(r-1):x^=q^(1<<(r-1))
        return x
    return [[f(x),f(z)] for x,z in C]
def rank(V):
    b={}
    for v in V:
        while v:
            k=v&-v
            if k not in b:b[k]=v;break
            v^=b[k]
    return len(b)
def missing(C,pauli,r):
    assert rank([x for c in C for x in c])==r
    assert all(sum(((x>>i&1)*(z>>j&1))^((x>>j&1)*(z>>i&1)) for x,z in C)%2==0
               for i,j in combinations(range(r),2))
    A=[[0],[],[],[]]
    for x,z in C:
        for j in [3,2,1]:
            A[j].extend(v^w for v in A[j-1] for w in ([x,z,x^z] if pauli else [x]))
    B=set().union(*A)
    assert len(B)==sum(comb(len(C),k)*(3 if pauli else 1)**k for k in range(4))
    assert (1<<r)*len(B)**2<2**63
    a=np.zeros(1<<r,dtype=np.int64)
    a[list(B)]=1
    for cycle in range(2):
        for i in range(r):
            v=a.reshape(-1,2,1<<i)
            u=v[:,0].copy()
            np.add(u,v[:,1],out=v[:,0]);np.subtract(u,v[:,1],out=v[:,1])
        if not cycle:a*=a
    assert not (a&((1<<r)-1)).any()
    a>>=r
    assert int(a.min())==0 and int(a[0])==int(a.max())==len(B) and int(a.sum())==len(B)**2
    return set(map(int,np.flatnonzero(a==0)))
def run(rec):
    C=rec['initial']
    for r,g,_ in rec['steps'][:-1]:C=project(C,r,g)
    r,g,_=rec['steps'][-1]
    assert project(C,r,g)==rec['columns']
    H=missing(C,rec['model']=='P',r)
    assert g in H
    planes=[(a,b,a^b) for a,b in combinations(sorted(H),2) if b<a^b and a^b in H]
    deg=Counter(x for B in planes for x in B)
    terminal=sorted(H-deg.keys())
    assert g in terminal
    # A three-space of holes would have every nonzero element on three planes inside it.
    candidates={v for v in H if deg[v]>=3}
    for a,b,c in planes:
        if {a,b,c}<=candidates:
            assert not any(x not in (a,b,c) and all(x^t in candidates for t in (a,b,c)) for x in candidates)
    report=dict(n=len(C),r=r,g=g,holes=len(H),planes=len(planes),degrees=sorted(Counter(deg[v] for v in H).items()),
                terminal_lines=len(terminal),p_optimal=str(Fraction(len(terminal),len(H))),terminal_planes=len(planes))
    print(report,flush=True)
    return dict(**report,columns=C,missing=sorted(H),plane_list=planes)
if __name__=='__main__':
    assert __debug__
    raw=json.loads((p/'witness_three.json').read_text(encoding='utf8'))
    rows=[run(a) for a in raw['examples']]
    (p/'syndrome_kernels.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
