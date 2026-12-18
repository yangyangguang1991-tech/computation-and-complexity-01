"""Verify the finite weighted forest table and the distance-shell bounds.
The program deliberately allows many non-graphical degree lists."""
from pathlib import Path
import json
from math import comb
from fractions import Fraction as F
def gen(n,maxk):
    if n==0:
        yield ()
    for k in range(min(maxk,n),1,-2):
        for tail in gen(n-k,k):
            yield (k,)+tail

def table(n):
    rows=set()
    cases=0
    for a in range(n//2,5*n//2-6):
        upper=((n-8)*(a-n+1)+15*(n//2-2))//3
        if upper<0:continue
        goal=n*(a+1)-2*a-3*upper
        for comps in gen(n,n):
            if a<n-len(comps) or a>sum(comb(k,2) for k in comps):continue
            k=comps[0]
            j=n-k
            if j>=6:
                loss=sum(F(a+3,2) if x==2 else x*x-3*x+a+3 for x in comps)
                assert loss<goal
                cases+=1
                continue
            for d in range(1,min(k,n-4),2):
                e=max(i for i in range(1,d+1,2)
                    if i-1+max(0,i-1-(n-1-d))//2<=a-d)
                loss=a+1-d+d*d+(k-1-d)*e+{0:0,2:2,4:13}[j]
                cases+=1
                if goal<=loss:rows.add((a,k,d,goal,loss))
    assert rows and all(x[2]==n-5 and x[-1]-x[-2]<15 for x in rows)
    return dict(n=n,profiles=cases,rows=sorted(rows))
def shells():
    # Expand unnormalized character sums instead of substituting constants.
    def levels(n):
        return [sum((-1)**i*comb(d,i)*comb(n-d,n//2-i) for i in range(n//2+1))
            for d in range(0,n//2+1,2)]
    v=levels(32)
    far=(42*v[1]+(480-42)*v[2])//(v[2]-max(v[3:]))
    assert 480-1-31-70>4*far+28
    v=levels(16)
    assert v==[12870,-858,198,-90,70]
    def feasible(y,a):
        total=112-y-a
        for e in range(total+1):
            for f in range(total-e+1):
                c=total-e-f
                if sum(x*w for x,w in zip(v,[y,a,c,e,f]))==0:
                    yield (c,e,f)
    # For every nonhole off the twelve neighbors, there are at least 18
    # holes at distance two. The total charge for distant holes is bounded.
    exterior=[(a,c,e,f)for a in range(18,22)for c,e,f in feasible(0,a)]
    cap=4*max(9*e+4*f for a,c,e,f in exterior)
    assert cap==396
    plausible=[]
    for a in range(0,19):
        for c,e,f in feasible(1,a):
            for M in range(e+f,113):
                for E in range(0,13,2):
                    if E>M or 9*(M-E)>cap: continue
                    # E of the M holes contain all four covered positions.
                    # If E=12 one also contains the coordinate of y.
                    if e+f+int(E==12)>M:continue
                    plausible.append([a,c,e,f,M,E])
    assert plausible==[[18,38,55,0,56,12]]
    # Equality gives zero excess in the original triple incidences.
    # Therefore each reflected mixed pair needs its own weight-five hole.
    # For each i in I at least four additional weight-five holes contain i.
    assert 55+1+4>56
    return dict(far32=far,cap16=cap,exterior16=exterior,last16=plausible)
def run():
    return dict(passed=True,forest=[table(n) for n in [16,32]],shells=shells())
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    o=run()
    print(o)
    Path(__file__).with_suffix('.json').write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
