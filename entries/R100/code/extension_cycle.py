"""Research continuation. Test odd cycles at r=n-3. Only the three
finite lengths are checked here. Uses integers and rational arithmetic."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import json

def test(n):
    m=n//2
    r=n-3
    H=n*r//4
    f=[0,0]
    for v in range(2,H+1):
        f.append(max(f[i]+f[v-i]+i for i in range(1,v//2+1)))
    def cap(v):return n*f[v]//(n-2)
    mu=Q(15,(n-3)*(n-5))
    lam=Q(3,n-3)
    nu=Q(105,(n-3)*(n-5)*(n-7))
    feasible=[i for i in range(1,H+1,2) if 4*cap(i)>=n*(i-r)]
    assert max(feasible)<2*n-9
    samples=[]
    def gap(B,g,c,b):
        w=m*(r-B)+2*b
        S=4+Q(2*c,g)
        A=S-4+Q(3*B*(g-m+4),2*g)
        return n-1-((1-lam-2*mu)*A+(lam+mu)*(2*S-3)+mu*(2*b-1)+w*(nu+(lam-nu)*Q(g-m+5,g)))
    for B in feasible:
        for g in range(m+1,B+1,2):
            q=B-g
            c=min(2*q,q+g)
            h=f[q] if q<g else cap(q)
            b=min(cap(B),g+c+h)
            if b<g or m*(r-B)+2*b<0:continue
            samples.append((gap(B,g,c,b),B,g))
    bad=[]
    for d,B,g in samples:
        if d>0: continue
        q=B-g
        h=f[q] if q<g else cap(q)
        for c in range(min(2*q,q+g)+1):
            for b in range(max(g+c,n*(B-r)//4),min(cap(B),g+c+h)+1):
                w=m*(r-B)+2*b
                if w and (n-w)*(n-3)>6*b:continue
                if gap(B,g,c,b)>0:continue
                # D vertices with two attachments inject into the g-cycle
                # and only cyclically consecutive images can be adjacent.
                D=c-q
                assert 0<D<=g
                ub=D-int(D<g)+m*(q-D)
                assert b-g-c>ub
                bad.append([B,g,q,c,b,w,D,b-g-c,ub])
    return dict(n=n,max_B=max(feasible),pairs=len(samples),gap_min=str(min(samples)[0]),rejected_by_attachment=bad)
def independent32():
    # Enumerate every exterior edge count and crossing count. Weaken the
    # exterior cap by allowing it to be nonbipartite regardless of q.
    # Derive kernel entries by summing character signs in an ordinary cube.
    n,m,r=32,16,29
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
    bad=[]
    for v in range(m+1,H+1,2):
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
                    bad.append([v,g,c,b,w,min(margins)])
    return dict(items=items,excluded=bad)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=dict(passed=True,primary=[test(n) for n in [32,64,128]],secondary32=independent32())
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
