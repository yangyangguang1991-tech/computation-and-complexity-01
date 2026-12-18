"""Exact rational screen for the odd cycle proof. No graph database."""
from fractions import Fraction as Q
from pathlib import Path
import json
def bounds(N):
    f=[0,0]
    for v in range(2,N+1):
        f.append(max(f[i]+f[v-i]+i for i in range(1,v//2+1)))
    return f
def small():
    n=16
    f=bounds(32)
    def cap(v):return n*f[v]//(n-2)
    def inner(q,g):return f[q] if q<g else cap(q)
    rows=[]
    for B in range(2,33,2):
        if 4*(B-8)>cap(B):continue
        for g in range(9,B+1,2):
            q=B-g
            # At q=g=9 a non-bipartite rest is exactly a 9-cycle.
            h=f[q] if q==g==9 else inner(q,g)
            b=min(cap(B),g+2*q+h)
            if b>=4*(B-8):rows.append([B,g,b])
    assert rows==[[10,9,11],[12,9,17],[14,9,24],[16,9,32],[18,9,40]]
    checks=[]
    for B,g,bmax in rows:
        for b in range(max(g,4*(B-8)),bmax+1):
            w=8*(8-B)+2*b
            if w and (16-w)*13>6*b:continue
            if B==12:
                assert b==16 and 2*(b-g)<16-(g-8)
            else:
                q=B-g
                assert q in [5,7,9] and b==g+2*q+f[q]
                assert f[q]>(q if q==9 else q-1)
            checks.append([B,b,w])
    return dict(rows=rows,after_holes=checks,upper=[cap(v) for v in range(20,33,2)])
def cycle(n):
    m=n//2
    r=n-4
    H=n*r//4
    f=bounds(H)
    cap=lambda v:n*f[v]//(n-2)
    mu=Q(15,(n-3)*(n-5))
    lam=Q(3,n-3)
    nu=Q(105,(n-3)*(n-5)*(n-7))
    assert lam>nu and 1-lam-2*mu>0
    okB=[]
    gaps=[]
    for B in range(0,H+1,2):
        if 2*cap(B)<m*(B-r):continue
        okB.append(B)
        for g in range(m+1,B+1,2):
            q=B-g
            h=f[q] if q<g else cap(q)
            c=min(2*q,q+g)
            b=min(cap(B),g+c+h)
            w=m*(r-B)+2*b
            if w<0 or b<g:continue
            S=4+Q(2*c,g)
            A=S-4+Q(3*B*(g-m+4),2*g)
            near=Q(g-m+5,g)
            rhs=(1-lam-2*mu)*A+(lam+mu)*(2*S-3)+mu*(2*b-1)
            rhs+=w*(nu+(lam-nu)*near)
            margin=n-1-rhs
            assert margin>0,(n,B,g,b,w,margin)
            gaps.append((margin,B,g,b,w))
    gap,B,g,b,w=min(gaps)
    assert max(okB)<2*n-8
    return dict(n=n,maxB=max(okB),pairs=len(gaps),gap=str(gap),minimizer=[B,g,b,w])
def run():
    return dict(passed=True,small=small(),cycles=[cycle(n) for n in [32,64,128]])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    o=run()
    print(o)
    Path(__file__).with_suffix('.json').write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
