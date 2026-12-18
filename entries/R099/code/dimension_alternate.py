"""Independent screen for all short odd cycles. Compute unnormalized
Krawtchouk coefficients and enumerate b itself, with intentionally looser caps.
No imports from the primary recurrence or any numerical package."""
from math import comb
from fractions import Fraction
from pathlib import Path
import json

def arithmetic(n):
    m=n//2
    r=n-4
    H=n*r//4
    P=[0]
    for j in range(H):
        P.append(P[-1]+j.bit_count())
    for v in range(2,H+1):
        assert all(P[i]+P[v-i]+i<=P[v] for i in range(1,v//2+1))
    # raw radial sums for distances 0,2,...,m
    raw=[sum((-1)**i*comb(h,i)*comb(n-h,m-i) for i in range(m+1))
         for h in range(0,m+1,2)]
    C,K2,K4,K6,K8=raw[:5]
    assert K6==min(raw[2:]) and K8==max(raw[3:]) and K2+K4-2*K6<0
    used=[]
    count=0
    for v in range(m+2,H+1,2):
        for b in range(max(m+1,n*(v-r)//4),n*P[v]//(n-2)+1):
            assert (v+r)<3*n-12
            w=m*(r-v)+2*b
            assert w>=0
            for g in range(m+1,min(v,b)+1,2):
                j=v-g
                # Even without the two-common-neighbor cap and without
                # imposing bipartiteness on the remaining graph
                if (b-g-2*j)*(n-2)>n*P[j]:continue
                # Sum the radial conditions over both choices of point at
                # the cycle edges. S and A below are totals, not averages.
                S=8*v # 2*(4*g+4*j)
                A=S-8*g+3*v*(g-m+4)
                # first charge all D except diagonal and close points at K6.
                # Every nearby disjoint edge also forces one distance-4 point.
                near=A-2*S+6*g
                left=2*g*C+A*K2+near*K4+(2*g*(2*b-1)-A-near)*K6
                right=2*w*((g-m+5)*K4+(m-5)*K8)
                assert left>right,(n,v,b,g)
                used.append((Fraction((left-right)*(n-1),2*g*C),v,b,g,w))
                count+=1
    margin,v,b,g,w=min(used)
    return dict(n=n,tested=count,margin=str(margin),worst=[v,b,g,w])
def small():
    # No caps on cycles in this pass except the edge bound from
    # coordinate cuts and the size restriction from a shortest odd cycle.
    P=[sum(j.bit_count() for j in range(i)) for i in range(33)]
    out=[]
    for v in range(10,33,2):
        for b in range(max(9,4*(v-8)),8*P[v]//7+1):
            w=8*(8-v)+2*b
            if w and 13*(16-w)>6*b:continue
            for g in range(9,min(v,b)+1,2):
                j=v-g
                if (b-g-2*j)>(P[j] if j<=g else 8*P[j]//7):continue
                if g-8+2*(b-g)<16:reason='private coordinate'
                else:
                    # Equality in the external incidence bound forces
                    # every extra vertex to have two cycle neighbors.
                    assert j<=g and b==g+2*j+P[j] and P[j]>j-int(j<g)
                    # Two such vertices if adjacent map to neighboring centers.
                    # Reject any forced closed odd walk shorter than g.
                    for h in range(1,g):
                        ok=True
                        for p in (-1,1):
                            for z in (-1,1):
                                a=(h+z-p)%g
                                even=a if a%2==0 else g-a
                                if even+3<g:ok=False
                        if ok:assert h in (1,g-1)
                    reason='cycle incidence'
                out.append((v,b,g,reason))
    assert [x[:2] for x in out]==[(12,16),(14,24),(16,32),(18,40)]
    return out
def run():return dict(passed=True,small=small(),cycles=[arithmetic(n) for n in (32,64,128)])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
