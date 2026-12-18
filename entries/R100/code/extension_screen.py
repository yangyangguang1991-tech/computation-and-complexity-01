"""Odd cycle contradiction at deficit n-2. All finite checks are exact.
See Section 6 in the paper for the combinatorial inequalities."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import json

def test(n):
    m=n//2
    r=n-2
    H=n*r//4
    f=[0,0]
    for v in range(2,H+1):
        f.append(max(f[i]+f[v-i]+i for i in range(1,v//2+1)))
    def cap(v):return n*f[v]//(n-2)
    mu=Q(15,(n-3)*(n-5))
    lam=Q(3,n-3)
    nu=Q(105,(n-3)*(n-5)*(n-7))
    feasible=[i for i in range(0,H+1,2) if 4*cap(i)>=n*(i-r)]
    assert max(feasible)<2*n-12
    samples=[]
    def gap(B,g,c,b):
        w=m*(r-B)+2*b
        S=4+Q(2*c,g)
        A=S-4+Q(3*B*(g-m+4),2*g)
        return n-1-((1-lam-2*mu)*A+(lam+mu)*(2*S-3)+mu*(2*b-1)+w*(nu+(lam-nu)*Q(g-m+5,g)))
    for B in feasible:
        for g in range(m+1,B+1,2):
            q=B-g
            for c in range(min(2*q,q+g)+1):
                D=max(0,c-q)
                b=min(cap(B),g+c+cap(q),g+c+D-int(0<D<g)+2*(q-D)+cap(q-D))
                w=m*(r-B)+2*b
                if b<g+c or w<0:continue
                if w and (n-w)*(n-3)>6*b:
                    b=n*(B-r)//4
                    if b<g+c:continue
                    w=0
                samples.append((gap(B,g,c,b),B,g,c,b,w))

    lowest,B,g,c,b,w=min(samples)
    assert lowest>0
    return dict(n=n,max_B=max(feasible),tested=len(samples),gap=str(lowest),worst=[B,g,c,b,w])

def run():
    return dict(passed=True,screen=[test(n) for n in (32,64,128)])
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    o=run()
    print(o)
    Path(__file__).with_suffix('.json').write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
