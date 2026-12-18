"""Exact certificates for homogeneous reversible local Markov scheduling, Python 3.9+."""
from fractions import Fraction as F
from itertools import product,permutations
from math import prod
from collections import Counter
import json

def poly(c,l):
    return 9*c*c-(8+5*l+5*l*l)*c+l**3+4*l*l+4*l

def root(l):
    a,b=F(7,8),F(1)
    assert poly(a,l)<=0<=poly(b,l)
    for _ in range(105):
        m=(a+b)/2
        if poly(m,l)>0:b=m
        else:a=m
    return a,b

def log_inv(x):
    t=(1-x)/(1+x);t2=t*t
    # -ln(x) = 2*(t+t^3/3+...); positive remainder.
    s=sum(2*t**(2*j+1)/(2*j+1) for j in range(10))
    return s,s+2*t**21/(21*(1-t2))

def coef(c):
    return (1/log_inv(c[0])[1],1/log_inv(c[1])[0])

def interval(r,digits=11):
    scale=10**digits
    def fmt(n):return ('-' if n<0 else '')+str(abs(n)//scale)+'.'+str(abs(n)%scale).zfill(digits)
    return [fmt(r[0]*scale//1),fmt(-((-r[1]*scale)//1))]

def optimal():
    l,u=F('-0.256696972202'),F('-0.256696972201')
    a,b=root(l);c,d=root(u)
    def deriv(x,y): return 5*(1+2*x)*y-(3*x*x+8*x+4)
    assert deriv(l,b)<0<deriv(u,c)
    ro=(a-2*(u-l),b)
    opt=coef(ro)
    iid=coef((F(8,9),F(8,9)))
    gain=100*(1-opt[1]/iid[0]),100*(1-opt[0]/iid[1])
    return dict(lambda_bracket=[str(l),str(u)],rho=interval(ro),coefficient=interval(opt,9),
                iid=interval(iid,9),no_repeat=interval(coef(root(F(-1,2))),9),
                gain_percent=interval(gain,8),nearly_optimal_rational=interval(coef(root(F(-257,1000))),9))

def tens(W):
    return [[W[i//3][j//3]*W[i%3][j%3] for j in range(9)] for i in range(9)]
def finite_check(W,den,lim):
    k=tens(W);Q=den*den
    assert all(sum(row)==Q for row in k)
    checks=0
    for w in range(9):
        cur=[int(x!=w) for x in range(9)]
        for n in range(1,lim+1):
            raw=sum(prod(k[x][y] for x,y in zip(path,path[1:])) for path in product(range(9),repeat=n) if w not in path)
            assert raw==sum(cur)
            cur=[0 if j==w else sum(cur[i]*k[i][j] for i in range(9)) for j in range(9)]
            checks+=1
    return checks
def symmetry():
    W=((3,2,1),(2,2,2),(1,2,3))
    perms=list(permutations(range(3)))
    bar=[[sum(W[g[i]][g[j]] for g in perms) for j in range(3)] for i in range(3)]
    expect=tens(bar)
    for i,j in product(range(9),repeat=2):
        s=sum(W[g[i//3]][g[j//3]]*W[h[i%3]][h[j%3]] for g in perms for h in perms)
        assert s==expect[i][j]
    return 81

def to_mask(mask,pi):return sum(1<<pi[i] for i in range(9) if mask>>i&1)
def shapes():
    G=[]
    for a,b in product(permutations(range(3)),repeat=2):
        G.extend([[3*a[i//3]+b[i%3] for i in range(9)],[3*b[i%3]+a[i//3] for i in range(9)]])
    counts=Counter(min(to_mask(m,p) for p in G) for m in range(1,511))
    assert sum(counts.values())==510
    return counts

def power_interval(num,den,m):
    unit=1<<128
    lo=num*unit//den;hi=-((-num*unit)//den)
    a=b=unit
    while m:
        if m&1:a,b=a*lo//unit,-((-b*hi)//unit)
        lo,hi=lo*lo//unit,-((-hi*hi)//unit)
        m//=2
    return F(a,unit),F(b,unit)

def quantiles(di,off,orbits,m=10**6):
    W=[[di if i==j else off for j in range(3)] for i in range(3)]
    k=tens(W);Q=(di+2*off)**2
    states=[]
    for mask,count in orbits.items():
        rem=[i for i in range(9) if not (mask>>i&1)]
        tr=[[k[i][j] for j in rem] for i in rem]
        bits=bin(mask).count('1')
        states.append(([-count,count][bits%2],bits,tr,[1]*len(rem)))
    # For n>=1 the contribution from avoiding all nine is zero. bad over the 9 is alternating.
    out={name:{} for name in ['one','all']};prev={}
    denom=9
    for n in range(1,320):
        any_bad=sum(mult*sum(cur) for mult,bits,tr,cur in states)
        one_bad=next(sum(cur) for mult,bits,tr,cur in states if bits==1)
        for mode,v in [('one',one_bad),('all',any_bad)]:
            assert 0<=v<=denom
            bounds=power_interval(denom-v,denom,m)
            for alpha in [F(1,20),F(1,2),F(19,20)]:
                if str(alpha) not in out[mode] and bounds[0]>=alpha:
                    assert prev[mode][1]<alpha
                    out[mode][str(alpha)]=n
            prev[mode]=bounds
        if all(len(o)==3 for o in out.values()):return out
        for mult,bits,tr,cur in states:
            cur[:]=[sum(v*w for v,w in zip(row,cur)) for row in tr]
        denom*=Q
    raise AssertionError("quantile out of range")

def mask_quantiles(di,off,m=10**6):
    """Independent forward algorithm on (mask,last), without inclusion-exclusion."""
    from math import exp,log1p
    W=[[di if i==j else off for j in range(3)] for i in range(3)]
    P=tens(W);den=(di+2*off)**2
    updates=[[(j,w/den) for j,w in enumerate(row) if w] for row in P]
    destinations=[[(mask|(1<<j))*9+j for j in range(9)] for mask in range(511)]
    cur=[0.0]*(512*9)
    for j in range(9):cur[(1<<j)*9+j]=1.0/9
    out={'one':{},'all':{}}
    for n in range(1,320):
        any_bad=sum(cur)
        one_bad=sum(sum(cur[mask*9:mask*9+9]) for mask in range(0,511,2))
        for mode,bad in [('one',one_bad),('all',any_bad)]:
            succ=0.0 if bad>=1 else exp(m*log1p(-bad))
            for alpha in [F(1,20),F(1,2),F(19,20)]:
                if succ>=float(alpha):out[mode].setdefault(str(alpha),n)
        if all(len(x)==3 for x in out.values()):return out
        nxt=[0.0]*len(cur)
        for mask in range(1,511):
            for i in range(9):
                mass=cur[mask*9+i]
                if not mass:continue
                for j,p in updates[i]:
                    ix=destinations[mask][j]
                    if ix<511*9:nxt[ix]+=mass*p
        cur=nxt
    raise AssertionError('mask DP exceeded horizon')

def directed():
    weights=[6,19,5]
    W=[[weights[(j-i)%3] for j in range(3)] for i in range(3)]
    M=tens(W);v=[1]*8
    for _ in range(32):
        u=[sum(M[i][j]*v[j-1] for j in range(1,9)) for i in range(1,9)]
        ratios=[F(a,900*b) for a,b in zip(u,v)]
        v=u
    c=min(ratios),max(ratios)
    assert F('0.87757096578608')<c[0]<=c[1]<F('0.87757096578610')
    return {'cw_weights':weights,'rho':interval(c,14),'coefficient':interval(coef(c),10),
            'iterations':32,'uniform_target_by_translation':True}

def main():
    masks=shapes()
    kernels=[('iid',1,1),('no_repeat',0,1),('near_optimal',162,419)]
    finite=sum(finite_check([[di if i==j else off for j in range(3)] for i in range(3)],di+2*off,4) for _,di,off in kernels)
    finite+=finite_check(((3,2,1),(2,2,2),(1,2,3)),6,4)
    exact={name:quantiles(di,off,masks) for name,di,off in kernels}
    forward={name:mask_quantiles(di,off) for name,di,off in kernels}
    assert exact==forward
    print(json.dumps(dict(symmetrized_entries=symmetry(),enumerated_survivals=finite,optimal=optimal(),
                          nontrivial_orbits=len(masks),million_pairs=exact,independent_mask_dp=forward,
                          directed_counterexample=directed()),indent=2,sort_keys=True))
if __name__=='__main__':main()
