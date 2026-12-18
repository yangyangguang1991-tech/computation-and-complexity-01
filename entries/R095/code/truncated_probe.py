"""Probe the large N limit of the normalized edge weights."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from symmetric_polys import central,at,trim,add,scale,sub
def mul(a,b):
    if not a or not b:return []
    v=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:v[i+j]+=x*y
    return trim(v)

def row0(m):
    return [central(j) for j in range(m+2)]
def nextrow(q,r):
    v=[]
    for j in range(1,len(q)):
        a,b=q[j],q[j-1]
        h=add([0]+a,mul(b,[(r+j)**2,0,-1]))
        assert len(h)==j and h[-1]>0
        v.append(scale(h,F(1,h[-1])))
    return v+[q[-1]]
def hermite(m,r,b):
    R=r+m
    # b=None gives the infinite length limit
    N=None if b is None else R+b
    p=[]
    v=[1]
    for a in range(m%2,m+1,2):
        s=a*a
        f=prod((F(R+i+1,R-i) for i in range(a)),start=F(1))
        if N is not None:
            f*=prod(F(N-i,N+i+1) for i in range(a))
        delta=(f-at(p,s))/at(v,s)
        p=add(p,scale(v,delta))
        v=mul(v,[-s,1])
        if a:
            der=f*sum(F(1,R+i)-(F(1,N+i) if N is not None else 0) for i in range(1-a,a+1))/(2*a)
            d=(der-at([i*z for i,z in enumerate(p)][1:],s))/at([i*z for i,z in enumerate(v)][1:],s)
            p=add(p,scale(v,d))
            v=mul(v,[-s,1])
    return p

def solve(q,m,r,b):
    h=hermite(m,r,b)
    edges={}
    for j in range(m,0,-1):
        p=mul(q[j],q[j])[::2]
        x=(r+j)**2
        A=F(at(h,x),at(p,x))
        tmp=sub(scale(p,A),h)
        h=[]
        for t in tmp[:0:-1]:
            h.append(t+(h[-1]*x if h else 0))
        if tmp: assert tmp[0]+x*h[-1]==0
        h=trim(h[::-1])
        e=h[-1] if len(h)==j else F(0)
        edges[j]=e
    return edges
def probe(lim):
    for m in range(25,lim+1):
        q=row0(m)
        for r in range(5):
            edges=solve(q,m,r,None)
            neg=[j for j,v in edges.items() if v<0]
            if neg: print('negative asymptotic',m,r,neg,flush=True)
            q=nextrow(q,r)
        if m%5==0:print('progress',m,flush=True)
if __name__=='__main__':probe(int(sys.argv[1]))
