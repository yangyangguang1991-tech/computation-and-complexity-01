"""Exact small enumerations and directed integer bounds for star setting schedules. Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import comb,factorial,log
from functools import lru_cache
from collections import Counter
import json,sys
S=1<<170

def up(a,b): return (a+b-1)//b
def powend(x,n,hi):
    u=up(x.numerator*S,x.denominator) if hi else x.numerator*S//x.denominator
    ans=S
    while n:
        if n%2: ans=(up(ans*u,S) if hi else ans*u//S)
        n//=2
        if n: u=up(u*u,S) if hi else u*u//S
    return ans

@lru_cache(None)
def coupon(q,l):
    return F(sum((-1)**i*comb(q,i)*(q-i)**l for i in range(q+1)),q**l)

def online(q,m):
    # Clip to first 180 draws per individual color; probabilities outside cannot
    # enter the checked CDF at a smaller combined index.
    lim=180
    C=[(powend(coupon(q,l),m,False),powend(coupon(q,l),m,True)) for l in range(lim+1)]
    steps=[(max(0,C[i][0]-(C[i-1][1] if i else 0)),max(0,C[i][1]-(C[i-1][0] if i else 0))) for i in range(len(C))]
    lo=[S]+[0]*lim;hi=lo[:]
    for j in range(q):
        lo=[sum(lo[t-i]*steps[i][0] for i in range(t+1))//S for t in range(lim+1)]
        hi=[up(sum(hi[t-i]*steps[i][1] for i in range(t+1)),S) for t in range(lim+1)]
    def quant(a,b):
        x=y=0
        for n in range(lim+1):
            px,py=x,y;x+=lo[n];y+=hi[n]
            if b*x>=a*S:
                assert b*py<a*S
                return n
        raise AssertionError
    return [quant(1,20),quant(1,2),quant(19,20)]

def first(n,m):
    total=F(0)
    for a in range(3,n-5):
        for b in range(3,n-a-2):
            c=n-a-b
            if c<3: continue
            g=coupon(3,a)*coupon(3,b)*coupon(3,c)
            total+=F(comb(n,a)*comb(n-a,b)*powend(g,m,True),6*S)
    return total

def second(L,m):
    # Upper bound on E X^2 / (E X)^2 over balanced schedules (all weights exact).
    q=3;n=3*L;g=coupon(3,L)**3;f=1-g
    A=3**(2*L)
    val=[3*(2**(2*L-t)+2*2**(2*L-2*t))*3**t for t in range(L+1)]
    multi={(a,b):comb(L,a)*comb(L-a,b) for a in range(L+1) for b in range(L+1-a)}
    outcomes=Counter()
    # Exact symmetry permits sorting the three entries in the first row.
    for (a,b),w in multi.items():
        c=L-a-b
        if not a<=b<=c:continue
        sym=1 if a==c else 3 if a==b or b==c else 6
        for (d,e),v in multi.items():
            h=L-d-e; x=L-a-d;y=L-b-e;z=L-c-h
            if min(x,y,z)<0:continue
            t=sum(val[i] for i in (a,b,c,d,e,h,x,y,z))
            outcomes[t]+=sym*w*v*multi[x,y]
    tot=comb(n,L)*comb(2*L,L);assert sum(outcomes.values())==tot
    numerator=0
    for t,w in outcomes.items():
        pxy=min(g,1-2*f+F(t,A))
        numerator+=w*powend(pxy/g**2,m,True)
    return F(S*tot,numerator)

def general_second(n,m):
    if n%3==0:return second(n//3,m)
    sizes=[(n+2-i)//3 for i in range(3)]
    g=F(1)
    for l in sizes:g*=coupon(3,l)
    f=1-g;L=max(sizes);A=3**(2*L)
    val=[[3*(2**(h+k-t)+2*2**(h+k-2*t))*3**(2*L-h-k+t) for t in range(min(h,k)+1)] for h in sizes for k in sizes]
    multi=[{(a,b):comb(l,a)*comb(l-a,b) for a in range(l+1) for b in range(l+1-a)} for l in sizes]
    outcomes=Counter()
    for (a,b),w in multi[0].items():
        c=sizes[0]-a-b
        if b>sizes[1] or c>sizes[2]:continue
        for (d,e),v in multi[1].items():
            h=sizes[1]-d-e;x=sizes[0]-a-d;y=sizes[1]-b-e;z=sizes[2]-c-h
            if min(x,y,z)<0:continue
            t=sum(wt[i] for wt,i in zip(val,(a,b,c,d,e,h,x,y,z)))
            outcomes[t]+=w*v*multi[2][x,y]
    tot=comb(n,sizes[0])*comb(n-sizes[0],sizes[1]);assert sum(outcomes.values())==tot
    numerator=sum(w*powend(min(g,1-2*f+F(t,A))/g**2,m,True) for t,w in outcomes.items())
    return F(S*tot,numerator)

def compact(x,hi):
    # Rounding guaranteed toward the specified direction to millionths.
    return (up(x.numerator*10**6,x.denominator) if hi else x.numerator*10**6//x.denominator)

def small(q,n,m):
    rows=list(product(range(q),repeat=n))
    charts=[x for x in rows if x[0]==0 and all(x.count(a)>=q for a in range(q))]
    allterms=q*q
    def good(x,y):return len(set(zip(x,y)))==allterms
    masks=Counter(sum(1<<j for j,x in enumerate(charts) if good(x,y)) for y in rows)
    distribution={(1<<len(charts))-1:1}
    for i in range(m):
        nd=Counter()
        for x,w in distribution.items():
            for y,v in masks.items():nd[x&y]+=w*v
        distribution=nd
    ans=F(sum(v for x,v in distribution.items() if x),q**(n*m))
    if m<=2:
        one=F(sum(all(y.count(s)>=q for s in range(q)) for y in rows),q**n)
        assert ans==one**m
    return str(ans)

def verify():
    m=10**6;online_q=online(3,m);low={};high={}
    for n in (85,86,87,88,89,90):low[n]=min(1000000,compact(first(n,m),True))
    for n in (85,86,87,90,93,96,99,102):high[n]=compact(general_second(n,m),False)
    smalls={str((q,n,m)):small(q,n,m) for q,n,m in [(2,4,1),(2,4,2),(2,4,3),(2,5,3),(2,6,3),(2,7,2)]}
    return dict(online_quantiles=online_q,offline_success_upper_in_millionths=low,offline_success_lower_in_millionths=high,small_offline=smalls)
if __name__=='__main__':print(json.dumps(verify(),sort_keys=True,indent=2))
