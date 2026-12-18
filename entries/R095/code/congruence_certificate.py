"""Exact interval certificate for the third edge. Standard Python, no imports
from the research project. The interval bounds are the ones in the paper."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json

def certificate(N,k,steps=8):
    n=2*N
    def lo(i):
        return F(N-i,2)*(1-F(N-i-1,N-i)**(2*(k-i)))
    def hi(i):
        return (k-i)*(1-F(k-i,n-2*i))
    def delta(i):
        return F((n-k-i)**2,(n-2*i)*(n-2*i-1))
    def variance_bound(i,m):
        a=n-2*i
        R=N-i
        V=(1-F(1,a))*m/2-F(1,4)
        V-=a*(a-1)*(1-4*m/a)**2*(1-(1-F(1,(R-1)**2))**(2*(k-i)))/(32*m)
        return min(F(k-i-1,2),V)
    rho=prod(1-F(j,n-2) for j in range(k-1))
    extra=delta(2)*delta(1)*rho**2*(1-delta(0)/lo(0))
    assert extra>0
    u=lo(1)
    v=hi(1)
    assert 0<u<=v
    bounds=[]
    for h in range(steps):
        x=u+(v-u)*h/steps
        y=u+(v-u)*(h+1)/steps
        z=min(hi(0),y+1-(2*y+1)/n)
        A=max(lo(2),x-1+(2*x-1)/(n-4))-delta(2)
        v0=variance_bound(0,z)
        v1=variance_bound(1,y)
        assert 0<z<=F(n,4) and 0<y<=F(n-2,4)
        assert A>0 and v0>=0 and v1>=0
        t=min(v0,(3*A+1)/4)
        score=(x-t)*A-y*v1+t*(2*t-1)/3+extra
        assert score>0,(N,k,h,score)
        bounds.append(score)
    return min(bounds),bounds.index(min(bounds))
def large(k):
    def lo(i):return (k-i)*(1-F(2*(k-i)-1,2*(80-i)))
    v0=F(k-1,2)
    v1=F(k-2,2)
    A=lo(2)-1
    t=min(v0,(3*A+1)/4)
    delta1=(1-F(k-1,158))**2
    rho=1-F((k-1)*(k-2),316)
    score=(lo(1)-t)*A-(k-1)*v1+t*(2*t-1)/3+delta1*rho**2*(1-1/lo(0))
    assert score>0 and lo(0)>1 and rho>0
    return score
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    rows=[]
    for k in range(5,15):
        scores=[(s,N,h) for N in range(k,80) for s,h in [certificate(N,k)]]
        score,N,h=min(scores)
        rows.append(dict(k=k,pairs=len(scores),intervals=8*len(scores),min_N=N,min_h=h,
                         minimum=str(score),floor_10000=score*10000//1))
        print(k,len(scores),N,h,score*10000//1,flush=True)
    tails={k:str(large(k)) for k in range(5,8)}
    out=dict(passed=True,total_pairs=sum(r['pairs'] for r in rows),intervals=sum(r['intervals'] for r in rows),rows=rows,large=tails)
    print('large',tails,'total intervals',out['intervals'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
