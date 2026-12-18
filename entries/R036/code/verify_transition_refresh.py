"""Exact checks for independent global refreshes and a common positive holding time.
Python 3.9+, standard library only. No floating point is used for the certified quantiles.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import comb
import json


def atoms(probs):
    for x in product(*(range(len(a)) for a in probs)):
        v=F(1)
        for j,a in enumerate(probs):
            v*=a[x[j]]
        yield x,v


def masks(probs,requirements):
    law={}
    for x,p in atoms(probs):
        mark=tuple(int(tuple(x[i] for i in e) in A) for e,A,k in requirements)
        law[mark]=law.get(mark,0)+p
    return law


def time_rec(law,holds,quotas,limit):
    # Markov reward recursion at each physical round, retaining the residual dwell.
    initial=(tuple(0 for k in quotas),0,tuple(0 for k in quotas))
    states={initial:F(1)};ans=[F(0)]
    for t in range(limit):
        nxt={}
        for (counts,left,old),weight in states.items():
            options=((old,left,1),) if left else ((x,w,p*h) for x,p in law.items() for w,h in holds.items())
            for mark,w,p in options:
                new=tuple(min(k,z+a) for k,z,a in zip(quotas,counts,mark))
                key=(new,w-1,mark if w>1 else tuple(0 for k in quotas))
                nxt[key]=nxt.get(key,0)+weight*p
        assert sum(nxt.values())==1
        ans.append(sum(v for (z,_,_),v in nxt.items() if z==quotas))
        states=nxt
    return ans


def allowed_words(t,holds):
    if t==0:
        yield (),F(1)
    else:
        for w,p in holds.items():
            for tail,h in allowed_words(max(0,t-w),holds):
                yield (min(w,t),)+tail,p*h


def projected_failure_multi(probs,req,limit,holds):
    # Independent inclusion-exclusion, conditioning on each duration composition.
    # Iterate raw product-state rows, not the transition dictionary of time_rec.
    single=list(atoms(probs))
    @lru_cache(None)
    def component(sub,weights):
        cur={(0,)*len(sub):F(1)}
        for w in weights:
            nxt={}
            for x,p in single:
                hits=[tuple(x[v] for v in req[j][0]) in req[j][1] for j in sub]
                for z,h in cur.items():
                    a=tuple(val+w*bit for val,bit in zip(z,hits))
                    if all(k<req[j][2] for k,j in zip(a,sub)):
                        nxt[a]=nxt.get(a,0)+h*p
            cur=nxt
        return sum(cur.values())
    out=[]
    for t in range(limit+1):
        ans=F(0)
        for weights,h in allowed_words(t,holds):
            miss=0
            for size in range(1,len(req)+1):
                for sub in combinations(range(len(req)),size):
                    miss+=(-1)**(size+1)*component(sub,tuple(sorted(weights)))
            ans+=h*(1-miss)
        out.append(ans)
    return out


def quantiles(m=1000000):
    unit=1<<160
    def power(x):
        lo,hi=x.numerator*unit//x.denominator,-(-x.numerator*unit//x.denominator)
        a=b=unit;n=m
        while n:
            if n&1:
                a,b=a*lo//unit,-(-b*hi//unit)
            lo,hi=lo*lo//unit,-(-hi*hi//unit);n//=2
        return F(a,unit),F(min(b,unit),unit)
    @lru_cache(None)
    def done(r):
        return power(1-F(8,9)**r)
    @lru_cache(None)
    def renew(t,r): # Number of visited settings at t is at least r.
        if r<=1: return F(int(t>=1))
        h=r-1;z=min(h,(t-1-h)//2)
        return F(sum(comb(h,i) for i in range(z+1)),1<<h)
    @lru_cache(None)
    def prob(t,random):
        if not random:return done(t)
        ans=[F(0),F(0)]
        for r in range((t+2)//3,t+1):
            mass=renew(t,r)-renew(t,r+1)
            if mass:
                for k,v in enumerate(done(r)):ans[k]+=mass*v
        return ans
    out={}
    for mode in (False,True):
        D={}
        for target in (F(1,20),F(1,2),F(19,20)):
            lo,hi=0,1
            while prob(hi,mode)[0]<target:lo,hi=hi,2*hi
            while hi-lo>1:
                b=(hi+lo)//2
                if prob(b,mode)[0]>=target:hi=b
                else:lo=b
            a,c=prob(hi-1,mode)[1],prob(hi,mode)[0]
            assert a<target<=c
            D[str(target)]={'physical_round':hi,'previous_upper_ppm':-(-a*10**6//1),'current_lower_ppm':c*10**6//1}
        out['random_hold' if mode else 'iid_rows']=D
    return out


def repeated_quantiles(k=14,m=1000000):
    # Sum over all possible last (partly counted) segments and prior counts.
    U=1<<150
    @lru_cache(None)
    def b(n,d):
        return comb(n,d)*8**(n-d) if 0<=d<=n else 0
    @lru_cache(None)
    def c(n,d):
        return sum(b(n,j) for j in range(max(0,d+1)))
    @lru_cache(None)
    def pw(a,n):
        den=9**n
        lo,hi=a*U//den,-(-a*U//den)
        u=v=U;e=m
        while e:
            if e&1:u,v=u*lo//U,-(-v*hi//U)
            lo,hi=lo**2//U,-(-hi**2//U);e//=2
        return u,min(v,U)
    @lru_cache(None)
    def cdf(t,renew):
        if t<k:return F(0),F(0)
        if not renew:
            lo,hi=pw(9**t-c(t,k-1),t)
            return F(lo,U),F(hi,U)
        result=[0,0];mass=0
        for n in range((t+2)//3,t+1):
            for last in (1,2,3):
                rem=t-last-(n-1)
                if rem%2 or not 0<=rem//2<=n-1:continue
                r=rem//2;a=n-1-r
                prob=comb(n-1,r)*(2 if last==1 else 1)*(1<<(t-n))
                mass+=prob
                bad=sum(b(r,j)*(8*c(a,k-1-3*j)+c(a,k-1-last-3*j)) for j in range((k-1)//3+1))
                vals=pw(9**n-bad,n)
                for i in (0,1):result[i]+=prob*vals[i]
        assert mass==1<<t
        return tuple(F(v,U<<t) for v in result)
    out={}
    for renew in (False,True):
        ent={}
        for target in (F(1,20),F(1,2),F(19,20)):
            lo,hi=0,k
            while cdf(hi,renew)[0]<target:lo,hi=hi,2*hi
            while hi-lo>1:
                z=(lo+hi)//2
                if cdf(z,renew)[0]>=target:hi=z
                else:lo=z
            a,d=cdf(hi-1,renew)[1],cdf(hi,renew)[0]
            assert a<target<=d
            ent[str(target)]={'physical_round':hi,'previous_upper_ppm':-(-a*10**6//1),'current_lower_ppm':d*10**6//1}
        out['random_hold' if renew else 'iid_rows']=ent
    return out


def main():
    q=F(1,2);unif=[q,q];tern=[F(1,3)]*3
    fixtures=[
       ('binary_shared',[unif]*3,[((0,1),{(0,0),(1,1)},2),((1,2),{(1,0)},1),((2,),{(1,)},3)],{1:q,3:q},7),
       ('ternary_conflict',[tern,tern],[((0,1),{(0,0),(2,2)},2),((0,),{(0,),(1,)},3),((1,),{(1,)},1)],{1:F(1,3),2:F(2,3)},7),
       ('disjoint_asymmetric',[[F(1,3),F(2,3)],unif],[((0,),{(1,)},1),((1,),{(0,)},4)],{1:F(1,4),4:F(3,4)},8)]
    checks={}
    for name,probs,req,holds,end in fixtures:
        seq=time_rec(masks(probs,req),holds,tuple(a[2] for a in req),end)
        assert seq==projected_failure_multi(probs,req,end,holds)
        assert all(0<=a<=b<=1 for a,b in zip(seq,seq[1:]))
        checks[name]=list(map(str,seq))
    single=quantiles()
    assert single==repeated_quantiles(1)
    repeat=repeated_quantiles()
    assert [a['physical_round'] for a in repeat['iid_rows'].values()]==[328,346,378]
    print(json.dumps({'exact_completion_probabilities':checks,'million_pairs_k1':single,'million_pairs_k14':repeat},indent=2))

if __name__=='__main__':main()

