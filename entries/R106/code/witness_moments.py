"""Exact first two hole moments for binary flips at one error. Standard library."""
from itertools import combinations
from math import comb,prod,log,log2,ceil,exp,sqrt
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
import json,csv
def gauss(r,k):
    if not 0<=k<=r:return 0
    return prod(2**r-2**j for j in range(k))//prod(2**k-2**j for j in range(k))
@lru_cache(None)
def coeff(k,n,d):
    if n<0:return 0
    if d==0:return comb(2**k-1,n)
    if d==1:return 2**n*comb(2**(k-1)-1,n)
    assert d==2 and k>=2
    m=2**(k-2)-1
    def f(t):
        # Select i antipodal pairs and t-2i singletons outside the origin orbit.
        return sum(comb(m,i)*comb(m-i,t-2*i)*2**i*4**(t-2*i)
                   for i in range(max(0,t-m),min(m,t//2)+1))
    return f(n)+f(n-1)
def exact(n,r):
    a=b=c=0
    for k in range(r+1):
        if 2**k-1<n:continue
        M=gauss(r,k);L=gauss(r-1,k-1);P=gauss(r-2,k-2)
        z=(-1)**(r-k)*2**comb(r-k,2)
        f0=coeff(k,n,0)
        f1=coeff(k,n,1) if L else 0
        f2=coeff(k,n,2) if P else 0
        a+=z*M*f0
        b+=z*((M-L)*f0+L*f1)
        c+=z*((M-2*L+P)*f0+2*(L-P)*f1+P*f2)
    N=2**r
    u=Fraction(b*(N-1),a)
    v=u+Fraction(c*(N-1)*(N-2),a)-u*u
    assert 0<=c<=b<=a and v>=0
    return a,b,c,u,v
def check_small():
    rec=[]
    for r,n in [(3,3),(3,4),(4,5),(4,6),(4,7),(4,8)]:
        a=b=c=0
        V=set(range(1<<r))
        for A in combinations(range(1,1<<r),n):
            span={0}
            for x in A:span.update({x^y for y in span})
            if span!=V:continue
            H=V-{x^y for x in (0,)+A for y in (0,)+A}
            a+=1;b+=int(1 in H);c+=int(1 in H and 2 in H)
        assert (a,b,c)==exact(n,r)[:3]
        rec.append([r,n,a,b,c])
    return rec
def run():
    small=check_small()
    trials=[]
    total=0
    text=Path(__file__).with_name('witness_greedy.csv').read_text(encoding='utf8')
    for row in csv.DictReader(text.splitlines()):
        d={key:int(v) for key,v in row.items()}
        n,nu,D,j=d['n'],d['nu'],d['D'],d['j']
        total+=d['trials']
        assert D==nu*n+nu**2*comb(n,2) and ceil(2*log2(D))==d['start']
        assert j==int(log2(D/log(D))+0.5)
        assert d['trials']==d['above']+d['at']+d['one_below']+d['lower']
        assert d['arrivals']==d['trials']-d['above']
        d['mean_estimate']=(2**j-1)*exp(-D/2**j)
        d['stop_estimate']=exp(-d['mean_estimate'])
        d['observed_at']=d['at']/d['trials']
        d['observed_mean']=d['holes_at_j']/d['arrivals']
        if nu==1:
            a,b,c,u,v=exact(n,j)
            d.update(exact_mean=str(u),exact_variance=str(v),finite_mean=float(u),finite_variance=float(v))
            # Total variation estimate for reaching rank j from the chosen starting rank.
            err=0.
            for r in range(j+1,d['start']+1):
                *_,x,y=exact(n,r)
                if x==0:err=1;break
                err+=sqrt(float(y))/float(2*x)
            d['tv_upper_float']=min(1.,err)
        trials.append(d)
    return dict(passed=True,small_checks=small,trials=total,records=trials)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    out=run()
    print(out['small_checks'])
    print([{k:v for k,v in d.items() if not k.startswith('exact_')} for d in out['records']])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
