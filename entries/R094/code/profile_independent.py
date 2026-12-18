"""Independent rational checks of the displacement, the orbit formulas and reverse synthesis.
This file does not call the classification or construction checkers.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod
from collections import defaultdict,Counter
from pathlib import Path
import json

def stationary(roots,i):
    """Exact bisection of a logarithmic derivative in a simple adjacent gap."""
    a,b=roots[i:i+2]
    for j in range(74):
        y=(a+b)/2
        u=sum(1/(y-x) for x in roots)
        if not u:return y,y
        if u>0:a=y
        else:b=y
    return a,b

def displacement():
    # m=1 forces the inner zero of p to be zero. Compute all outer
    # shifts separately, comparing against a single inner critical point.
    cases=0
    for d in range(2,9):
        h=F(d-1,2)
        lo=F((d-1)*(2*d-1),6*(d+1))
        hi=F(d*d-1,3*d)
        assert 0<lo<hi
        for S in [h+F(1,2**18),h+F(13,2),h+13,F(2**22)]:
            b=[(S+j-h)**2 for j in range(d)]
            pure=[stationary(b,j) for j in range(d-1)]
            real=[stationary([F(0)]+b,j) for j in range(d)]
            lower=sum(a-y for (a,_),(_,y) in zip(real[1:],pure))
            upper=sum(x-bb for (_,x),(bb,_) in zip(real[1:],pure))
            base=sum(b)/(d*(d+1))
            assert 0<lower<=upper<=32*(d+1)**4
            assert max(lower,base-real[0][1])<=min(upper,base-real[0][0])
            if S==2**22: assert hi-F(1,1000)<lower<=upper<hi+F(1,1000)
            if S==h+F(1,2**18): assert lo-F(1,1000)<lower<=upper<lo+F(1,1000)
            cases+=1
    return cases

def binom(n,r):
    return 0 if r<0 or r>n else comb(n,r)
def pair(q,a,b,c):
    if a>q or b>q or c<0 or c>min(a,b):return 0
    return comb(q,a)*comb(a,c)*binom(q-a,b-c)
def orbit_tests():
    ntests=0
    for n,k in [(4,2),(5,2),(6,3),(7,3),(8,4)]:
        S=[x for x in range(1<<n) if x.bit_count()<=k]
        def abc(u,v):return u.bit_count(),v.bit_count(),(u&v).bit_count()
        data=defaultdict(list)
        for u,v in product(S,repeat=2):data[abc(u,v)].append(u^v)
        for (a,b,c),entries in data.items():
            e=a+b-2*c
            cnt=binom(e,a-c)*binom(n-e,c)
            for w in range(n+1):
                K=sum((-1)**j*binom(w,j)*binom(n-w,e-j) for j in range(e+1))
                assert cnt*K==sum((-1)**(s&((1<<w)-1)).bit_count() for s in entries)
                ntests+=1
            u,v=next((u,v) for u,v in product(S,repeat=2) if abc(u,v)==(a,b,c))
            raw=Counter()
            for j in range(n):
                i=1<<j
                u1,v1=u^i,v^i
                if max(u1.bit_count(),v1.bit_count())<k:
                    raw[abc(u1,v1)+(int(bool(u1&i)),int(bool(v1&i)))]+=1
            formula=Counter()
            for p,q,mult in [(1,1,c),(1,0,a-c),(0,1,b-c),(0,0,n-a-b+c)]:
                aa,bb,cc=a+1-2*p,b+1-2*q,c+1-p-q
                if mult and max(aa,bb)<k:formula[aa,bb,cc,1-p,1-q]+=mult
            assert raw==formula
        for flagged in [0,1]:
            Q=n-flagged
            mask=(1<<Q)-1
            for r in range(k+1):
                U=(1<<r)-1
                blocks=defaultdict(list)
                for x in S:
                    blocks[(x&U).bit_count(),(x&(mask^U)).bit_count(),x>>Q].append(x)
                for a,b in product(blocks,repeat=2):
                    raw=Counter((x&y).bit_count() for x in blocks[a] for y in blocks[b])
                    for c in range(k+1):
                        count=sum(pair(r,a[0],b[0],j)*pair(Q-r,a[1],b[1],c-j-a[2]*b[2])
                                  for j in range(k+1))
                        assert count==raw[c]
                        ntests+=1
    return ntests

def backward():
    # Instead of tracking only the top two coefficients, carry the entire
    # coordinate Gram at every level. Project onto the highest monomial,
    # update its adjacent pairs and propagate the orthogonal residual.
    def zeros():return [[F(0)]*6 for _ in range(6)]
    def accumulate(G,weight,p,q):
        for i,x in enumerate(p):
            if x:
                for j,y in enumerate(q):
                    if y:G[i][j]+=weight*x*y
    def positive(G):
        H=[row[:] for row in G]
        for i in range(6):
            assert H[i][i]>=0
            if H[i][i]==0:
                assert not any(H[i][i:])
                continue
            for a,b in product(range(i+1,6),repeat=2):
                H[a][b]-=H[i][a]*H[i][b]/H[i][i]
    def W(l,t):return prod((4-i)**2-t*t for i in range(l))
    def val(G,t):return sum(G[i][j]*t**(i+j) for i,j in product(range(6),repeat=2))
    pol=[[0,0,-4,0,1],[0,-4,0,1],[-1,0,1],[0,1],[1]]
    # Solve for the multipliers by norm at descending t rather than
    # using the values of g stated in the paper.
    old=[zeros() for _ in range(5)]
    for l in range(5):
        t=4-l
        u=sum(W(i,t)*val(old[i],t) for i in range(l))
        w=(F(1)-u)/(W(l,t)*sum(a*t**i for i,a in enumerate(pol[l]))**2)
        assert w>0
        accumulate(old[l],w,pol[l],pol[l])
    probabilities=[]
    for x in range(256):
        t=4-x.bit_count()
        p=sum(W(l,t)*val(old[l],t) for l in (2,4))
        assert p==int(abs(t) in (0,2))
        probabilities.append(int(p))
    records=[]
    for k in range(4,-1,-1):
        for l,G in enumerate(old):
            positive(G)
            assert not any(G[i][i] for i in range(6) if i>k-l or (i-k+l)%2)
        for t in range(-6,7):
            assert sum(W(l,t)*val(G,t) for l,G in enumerate(old))==1
        if k==0:break
        new=[zeros() for _ in range(k+1)]
        carry=F(0)
        q=[]
        edges=[]
        for l,G in enumerate(old):
            h=k-l
            a=G[h][h]
            carry=a-carry
            assert carry>=0
            edges.append(carry)
            p=[v/a if a else F(0) for v in G[h]]
            q.append(p)
            res=[row[:] for row in G]
            accumulate(res,-a,p,p)
            positive(res)
            R=4-l
            for i,j in product(range(5),repeat=2):
                if res[i][j]:
                    assert R>0 and l+1<=k
                    new[l][i+1][j+1]+=res[i][j]/R**2
                    new[l+1][i][j]+=res[i][j]/R**2
        assert carry==0
        for l in range(k):
            p,b=q[l:l+2]
            R=4-l
            lower=[((p[i-1] if i else 0)+R*R*b[i]-(b[i-2] if i>=2 else 0))/R for i in range(6)]
            upper=[(p[i]-(b[i-1] if i else 0))/R for i in range(6)]
            accumulate(new[l],edges[l],lower,lower)
            accumulate(new[l+1],edges[l],upper,upper)
        assert not any(map(any,new[-1]))
        records.append(list(map(str,edges[:-1])))
        old=new[:-1]
    assert old[0][0][0]==1
    return dict(edge_weights=records,accepted_strings=sum(probabilities),strings=len(probabilities))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    r=dict(passed=True,displacement_intervals=displacement(),orbit_counts=orbit_tests(),reverse=backward())
    s=json.dumps(r,indent=2)+'\n'
    Path(__file__).with_suffix('.json').write_text(s,encoding='utf8')
    print(s,end='')
