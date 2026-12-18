"""Test the proposed central alternating family using exact arithmetic.
Provisional. A failure is only an obstruction to this synthesis choice.
"""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json,sys

def poly(j,m):
    k=min(j,m+1)
    p=[F(0)]*(j-k)+[F(1)]
    for a in range(1-k,k,2):
        p=[x-a*y for x,y in zip([F(0)]+p,p+[F(0)])]
    return p
def weights(N,m):
    ps=[poly(N-l,m) for l in range(N+1)]
    def W(l,t):return prod((N-a)**2-t*t for a in range(l))
    def p(l,t):return sum(c*t**i for i,c in enumerate(ps[l]))
    g=[]
    for l in range(N+1):
        t=N-l
        mass=F(1)-sum(g[i]*W(i,t)*p(i,t)**2 for i in range(l))
        g.append(mass/(W(l,t)*p(l,t)**2))
        if g[-1]<0:return ps,g,('negative',l)
    for t in range(N+1):
        a=sum(g[i]*W(i,t)*p(i,t)**2 for i in range(N-m,N+1,2))
        assert a==int(t<=m and t%2==m%2),(N,m,t,a)
    return ps,g,None

def build(N,m,record=False):
    ps,g,err=weights(N,m)
    if err:return err
    old=[[[w*x*y for x in p] for y in p] for p,w in zip(ps,g)]
    trace=[]
    for k in range(N,0,-1):
        new=[[[F(0)]*(k-l) for j in range(k-l)] for l in range(k)]
        def inc(l,i,j,x):
            if x:
                assert l<k and i<k-l and j<k-l
                new[l][i][j]+=x
        carry=F(0)
        q=[]
        edges=[]
        for l,G in enumerate(old):
            a=G[-1][-1]
            carry=a-carry
            if carry<0:return ('negative edge',k,l)
            edges.append(carry)
            p=[v/a if a else F(0) for v in G[-1]]
            q.append(p)
            R=N-l
            for i,row in enumerate(G):
                for j,entry in enumerate(row):
                    v=entry-a*p[i]*p[j]
                    if v:
                        inc(l,i+1,j+1,v/R**2)
                        inc(l+1,i,j,v/R**2)
        assert carry==0
        if record:trace.append(list(map(str,edges[:-1])))
        for l in range(k):
            p,b=q[l:l+2]
            R=N-l
            lower=[((p[i-1] if i else 0)+R*R*(b[i] if i<len(b) else 0)-(b[i-2] if i>=2 else 0))/R for i in range(len(p)+1)]
            upper=[(p[i]-(b[i-1] if i else 0))/R for i in range(len(p))]
            for u,v in [(l,lower),(l+1,upper)]:
                for i,x in enumerate(v):
                    for j,y in enumerate(v):
                        if x and y:inc(u,i,j,edges[l]*x*y)
        old=new
    assert old==[[[F(1)]]]
    return dict(g=list(map(str,g)),edges=trace) if record else True
if __name__=='__main__':
    for N in range(2,int(sys.argv[1])+1):
        print(N, [build(N,m) for m in range(N)],flush=True)
