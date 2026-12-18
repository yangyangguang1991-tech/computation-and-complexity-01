"""Rational checks for the sharp Pauli design bound and disjoint pairs."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb
from collections import Counter
import json
if not __debug__: raise RuntimeError("Run without -O")
def layer(n,m):
    s=n-2*m
    B=[0]*(n+1)
    for j in range(m+1):
        for k in range(s+1):
            B[2*j+k]+=comb(m,j)*3**j*comb(s,k)
    assert sum(B)==2**n
    return B
def exact_small(n,m):
    """Enumerate all strings actually read by a setting, and all labeled matchings."""
    base=tuple(range(n))
    def match(S,k):
        if not k:
            yield [],S
            return
        if len(S)>2*k:
            for e,u in match(S[1:],k):
                yield e,[S[0]]+u
        for j in range(1,len(S)):
            for e,u in match(S[1:j]+S[j+1:],k-1):
                yield [(S[0],S[j])]+e,u
    counts=Counter()
    K=0
    for e,u in match(list(base),m):
        for perm in product(list(permutations([1,2,3])),repeat=m):
            for axes in product(range(1,4),repeat=len(u)):
                K+=1
                for tags in product(range(4),repeat=m):
                    P=[0]*n
                    for i,(a,b) in enumerate(e):
                        P[a]=tags[i]
                        P[b]=0 if not tags[i] else perm[i][tags[i]-1]
                    for mask in range(1<<len(u)):
                        for i,a in enumerate(u):P[a]=axes[i]*((mask>>i)&1)
                        counts[tuple(P)]+=1
    B=layer(n,m)
    for P in product(range(4),repeat=n):
        w=n-P.count(0)
        assert counts[P]*comb(n,w)*3**w==B[w]*K
    return dict(n=n,m=m,settings=K,checked=4**n)
def design_check(n,m):
    used=min(m,(n-1)//2)
    A=[comb(n,k)*3**k for k in range(n+1)]
    B=layer(n,used)
    S=sum(Q(x*x,y) for x,y in zip(A,B))
    if m==0:assert S==10**n
    s=n-2*m
    def derivative(t):
        return s*(3-t)*(1+3*t**4)+6*m*(1-t**3)*(1+t*t)
    left,right=Q(1),Q(3)
    for _ in range(32):
        mid=(left+right)/2
        if derivative(mid)>0:left=mid
        else:right=mid
    assert derivative(left)>=0>=derivative(right)
    t=(left+right)/2
    Z=(1+3*t)**n
    F=(1+t*t)**s*(1+3*t**4)**m
    assert sum(x*t**k for k,x in enumerate(A))==Z
    assert sum(y*t**(2*k) for k,y in enumerate(layer(n,m)))==F
    # Exact comparisons at a rational lower approximation to the maximum.
    assert S*F>=Z*Z
    assert (S-1)*(F-1)>=(Z-1)**2
    assert S*F<4*Z*Z
    return int(S*F*10**6/(Z*Z))
def scores():
    # Three consecutive decisions on one qubit. With the same hidden
    # parameter across shots, the weighted off-diagonal term must vanish.
    total=Q(0)
    v=[Q(i,7) for i in [1,2,4]]
    b=[Q(1,7),-Q(1,8),Q(2,7)]
    norm=Q(0)
    for x in product([-1,1],repeat=3):
        choices=[0,0 if x[0]>0 else 1,0 if x[0]==x[1] else 2]
        p=Q(1,8)
        u=[]
        for i,d in enumerate(choices):
            q=1+x[i]*b[d]
            p*=q
            u.append(x[i]*v[d]/q)
        norm+=p
        total+=p*sum(u[i]*u[j] for i in range(3) for j in range(i) if choices[i]==choices[j])
    assert total==0 and norm==1
    return dict(transcripts=8,cross_term=str(total),mass=str(norm))
def main():
    small=[exact_small(n,m) for n in range(1,6) for m in range(1+n//2)]
    cases=[(design_check(n,m),n,m) for n in range(1,65) for m in range(1+n//2)]
    a=Q(3,5)
    B=[2*a,3-2*a]
    assert sum(x*x/y for x,y in zip([6,9],B))==75
    return dict(status='ok',sharp_pair_design_2=75,matches=small,
                strings=sum(r['checked'] for r in small),rational_comparisons=len(cases),
                largest_observed_ratio_floor_millionths_n_m=max(cases),score=scores())
if __name__=='__main__':print(json.dumps(main(),indent=2))
