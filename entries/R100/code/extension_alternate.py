"""Alternative exact verification of the finite odd-cycle exclusion.
Test the edge count itself and only charge double attachments after the
radial test. The character sum is not normalized here."""
from math import comb
from pathlib import Path
import json
def independent(n):
    # Enumerate every exterior edge count and crossing count. Use the
    # coordinate cap even when the exterior is known to be bipartite.
    # Derive kernel entries by summing character signs in an ordinary cube.
    m,r=n//2,n-2
    H=n*r//4
    P=[0]
    for j in range(H):
        P.append(P[-1]+j.bit_count())
    for v in range(2,H+1):
        assert all(P[i]+P[v-i]+i<=P[v] for i in range(1,v//2+1))
    def cap(v):return n*P[v]//(n-2)
    raw=[sum((-1)**i*comb(h,i)*comb(n-h,m-i) for i in range(m+1))
        for h in range(0,m+1,2)]
    C,K2,K4,K6,K8=raw[:5]
    assert K6==min(raw[2:]) and K8==max(raw[3:]) and K2+K4-2*K6<0
    items=0
    need=[]
    maxB=max(v for v in range(0,H+1,2) if 4*cap(v)>=n*(v-r))
    assert maxB<2*n-12
    for v in range(m+2,H+1,2):
        for b in range(max(m+1,n*(v-r)//4),cap(v)+1):
            w=m*(r-v)+2*b
            if w and C+(w-1)*K2>2*b*K4:continue
            for g in range(m+1,min(v,b)+1,2):
                q=v-g
                for c in range(max(0,b-g-cap(q)),min(2*q,v,b-g)+1):
                    items+=1
                    S=8*g+4*c
                    A=S-8*g+3*v*(g-m+4)
                    near=A-2*S+6*g
                    left=2*g*C+A*K2+near*K4+(2*g*(2*b-1)-A-near)*K6
                    right=2*w*((g-m+5)*K4+(m-5)*K8)
                    if left>right:continue
                    # Enumerate all possible counts of doubly attached vertices.
                    # The index separation of two with a common exterior
                    # neighbor is +/-2, by the length-four test below.
                    def allowed(delta,length):
                        for x in (-1,1):
                            for y in (-1,1):
                                a=(delta+y-x)%g
                                for arc in [a,g-a]:
                                    if (arc+length)%2==1 and arc+length<g:return False
                        return True
                    near1={d for d in range(1,g) if allowed(d,3)}
                    near2={d for d in range(1,g) if allowed(d,4)}
                    assert near1=={1,g-1} and near2=={2,g-2}
                    assert 4 not in near2
                    margins=[]
                    for d in range(max(0,c-q),min(q,g,c//2)+1):
                        e=d-int(0<d<g)+2*(q-d)+cap(q-d)
                        margins.append(b-g-c-e)
                    assert margins and min(margins)>0
                    need.append([v,g,c,b,w,min(margins)])
    return dict(n=n,max_B=maxB,items=items,extra_checks=len(need),minimum=min([v[-1] for v in need],default=None),
                first=need[:1],last=need[-1:])
def run():
    return dict(passed=True,screen=[independent(n) for n in (32,64,128)])
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
