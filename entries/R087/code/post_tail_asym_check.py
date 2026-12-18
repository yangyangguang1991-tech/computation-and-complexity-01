"""Exact deadline verification for asymmetric four-point protocols."""
from itertools import product
from fractions import Fraction as Q
from math import prod
import json

def run(l,r,b,t):
    q=((1-r)/(1-l),(1-t)/(1-b),(1+l)/(1+r),(1+b)/(1+t))
    K=((r,t),(l,t),(l,b),(r,b))
    S=((1,t),(l,1),(-1,b),(r,-1))
    grid=set(product((l,0,r),(b,0,t)))|set(S)
    def step(V,j):
        T={}
        for z in grid:
            vals=[(w[j],V[w]) for w in grid if w[1-j]==z[1-j]]
            T[z]=min([V[z]]+[((h-z[j])*d+(z[j]-u)*e)/(h-u)
                for u,d in vals for h,e in vals if u<z[j]<h])
        return T
    def cyc(i,n):
        return prod(q[(i+j)%4] for j in range(n))
    A=B={z:Q(int(z not in S)) for z in grid}
    best=[]
    for m in range(15):
        if m<2:
            wa=wb=1
        else:
            wa=(r*cyc(2,m-2)/(1-b)-l*cyc(0,m-2)/(1+t))/(r-l)
            wb=(t*cyc(3,m-2)/(1+r)-b*cyc(1,m-2)/(1-l))/(t-b)
        assert A[0,0]==wa and B[0,0]==wb,(l,r,b,t,m,A[0,0],wa,B[0,0],wb)
        for i,z in enumerate(K):
            assert (A if i%2==0 else B)[z]==cyc(i,m)
        best.append((wa>wb)-(wa<wb))
        A,B=step(B,0),step(A,1)
    return 1 in best and -1 in best

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    vals=[Q(1,5),Q(1,3),Q(1,2),Q(4,5)]
    runs=[run(-l,r,-b,t) for l,r,b,t in product(vals,repeat=4)]
    print(json.dumps(dict(rectangles=len(runs),root_tests=2*15*len(runs),corner_tests=4*15*len(runs),
                          changing_preferred_starter=sum(runs),passed=True),indent=2))
