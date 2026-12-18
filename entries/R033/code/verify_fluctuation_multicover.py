"""Different local hit quotas. Exact verification and finite-input calculators (Python 3.9+)."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, factorial, log, log1p
import json
from pathlib import Path

from verify_overlap_profile import packing_simplex, parts, projection


def mass(counts, ps):
    n=sum(counts)
    mul=factorial(n)
    for c in counts:
        mul//=factorial(c)
    ans=F(mul)
    for i,p in enumerate(ps):
        k=sum(c for pat,c in enumerate(counts) if pat>>i&1)
        ans*=p**k*(1-p)**(n-k)
    return ans


def packing(req,probs,n):
    rows=defaultdict(list)
    limits={}
    column=0
    for vertices,symbols,k in req:
        r=len(vertices)
        ps=tuple(probs[v][a] for v,a in zip(vertices,symbols))
        faces=[I for size in range(1,r+1) for I in combinations(range(r),size)]
        for t in parts(n,1<<r):
            if t[-1]>=k:
                continue
            for I in faces:
                z=projection(t,I)
                key=(r,I,tuple(vertices[i] for i in I),tuple(symbols[i] for i in I),z)
                rows[key].append(column)
                if key not in limits:
                    limits[key]=mass(z,tuple(ps[i] for i in I))
            column+=1
    return min(F(1),packing_simplex(rows.values(),[limits[a] for a in rows],column))


def all_hit(one_subset,req,probs):
    target={}
    for i in one_subset:
        vs,symbols,_=req[i]
        for v,a in zip(vs,symbols):
            if v in target and target[v]!=a:
                return F(0)
            target[v]=a
    prob=F(1)
    for v,a in target.items():
        prob*=probs[v][a]
    return prob


def fixed_deficits(indices,req,probs,n):
    # First invert joint hit probabilities to exact hit sets in one row.
    r=len(indices)
    full=(1<<r)-1
    joint=[all_hit([indices[j] for j in range(r) if mask>>j&1],req,probs) for mask in range(1<<r)]
    exact=joint[:]
    for j in range(r):
        for mask in range(1<<r):
            if not mask>>j&1:
                exact[mask]-=exact[mask|1<<j]
    assert all(x>=0 for x in exact) and sum(exact)==1 and joint[0]==1
    pgf=[(tuple(int(bool(mask&1<<j)) for j in range(r)),x)
         for mask,x in enumerate(exact) if x]
    # Coefficients above each prescribed deficit may be discarded permanently.
    state={(0,)*r:F(1)}
    quotas=[req[i][2] for i in indices]
    for _ in range(n):
        nxt=defaultdict(F)
        for old,p in state.items():
            for hits,pr in pgf:
                new=tuple(a+b for a,b in zip(old,hits))
                if all(a<k for a,k in zip(new,quotas)):
                    nxt[new]+=p*pr
        state=nxt
    return sum(state.values(),F(0))


def miss_exact(req,probs,n):
    ans=F(0)
    for l in range(1,len(req)+1):
        ans+=(-1)**(l+1)*sum(fixed_deficits(ids,req,probs,n)
                               for ids in combinations(range(len(req)),l))
    return ans


def bin_tail_num(n,k,a,b):
    """Numerator over b**n for P(Bin(n,a/b)<k), using exact recurrence."""
    if k>n:
        return b**n
    if k<=0:
        return 0
    term=(b-a)**n
    total=term
    for j in range(1,k):
        term=term*(n-j+1)*a//(j*(b-a))
        total+=term
    return total


def pivot(m,k,p):
    a,b=p.numerator,p.denominator
    def over(n):
        return m*bin_tail_num(n,k,a,b)>b**n
    hi=k
    while over(hi):
        hi*=2
    lo=k-1
    while hi-lo>1:
        mid=(lo+hi)//2
        if over(mid):
            lo=mid
        else:
            hi=mid
    assert over(hi-1) and not over(hi)
    return hi


def occupancy(h,alphabet,k,selected):
    # Labelled word count, adding one alphabet symbol at a time.
    ways=[1]+[0]*h
    for j in range(alphabet):
        needed=k if j<selected else 0
        ways=[sum(comb(l,a)*ways[l-a] for a in range(needed,l+1)) for l in range(h+1)]
    return F(ways[h],alphabet**h)


def flower_success(m,k,n,core,petal,cores_used,petals_used):
    inner=[occupancy(h,petal,k,petals_used)**m for h in range(n+1)]
    vals=[F(1)]+[F(0)]*n
    for c in range(core):
        vals=[sum(comb(l,h)*vals[l-h]*(inner[h] if c<cores_used else 1) for h in range(l+1))
              for l in range(n+1)]
    return vals[n]/core**n


def kl(x,p):
    ans=x*log(x/p) if x else 0.
    return ans+((1-x)*log((1-x)/(1-p)) if x!=1 else 0.)


def bucket_threshold(s,h,k,p):
    if not (1<=h<=s and k>=1 and 0<p<=1/3+1e-15):
        raise ValueError("the implemented graph formula uses 0<p<=1/3, 1<=h<=s and k>=1")
    def feasible(t):
        z=k/t
        if z>=p*p:
            return True
        ustar=(p+z)/(1+p)
        if h==1:
            u=p
        elif t*kl(ustar,p)<=log(h):
            u=ustar
        else:
            lo,hi=ustar,p
            for _ in range(65):
                mid=(lo+hi)/2
                if t*kl(mid,p)>log(h):
                    lo=mid
                else:
                    hi=mid
            u=hi
        H=kl(u,p)+u*kl(z/u,p)
        return t*H<=log(s)
    lo=k/(p*p)
    if s==1:
        return lo
    hi=2*lo
    while feasible(hi):
        hi*=2
    for _ in range(65):
        mid=(lo+hi)/2
        if feasible(mid):
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def graph_threshold(edge_quotas,q):
    from verify_overlap_profile import peel
    if q<3 or not edge_quotas:
        raise ValueError("supply at least one edge and q >= 3")
    by_edge={}
    for u,v,k in edge_quotas:
        if not all(isinstance(x,int) for x in (u,v,k)) or k<1 or u==v:
            raise ValueError("expected distinct integer endpoints and a positive integer quota")
        e=tuple(sorted((u,v)))
        by_edge[e]=max(k,by_edge.get(e,0))
    K=max(by_edge.values())
    cutoff=(len(by_edge)+1).bit_length()
    if K>cutoff**2:
        return {'leading_rounds':K*q*q,'method':'largest_quota','buckets':[]}
    groups=defaultdict(list)
    for edge,k in by_edge.items():
        groups[k].append(edge)
    results=[]
    for k,edges in groups.items():
        _,buckets=peel(edges,q)
        for j,(s,h) in sorted(buckets.items()):
            results.append({'quota':k,'degree_bin':j,'edges':s,'centers':h,
                            'time':bucket_threshold(s,h,k,1/q)})
    return {'leading_rounds':max(x['time'] for x in results),'method':'degree_peeling','buckets':results}


def binary(*ps):
    return {i:[1-x,x] for i,x in enumerate(ps)}


def fixtures():
    return {
        'frequent_singletons':([((0,),(1,),1),((1,),(1,),2)],binary(F(2,3),F(3,4))),
        'frequent_star':([((0,1),(1,1),1),((0,2),(1,1),2)],binary(F(4,5),F(4,5),F(3,4))),
        'biased_conflict':([((0,1),(1,0),1),((1,2),(1,0),2)],binary(F(2,5),F(3,7),F(1,3))),
        'same_support':([((0,1),(0,0),1),((0,1),(1,1),2)],binary(F(1,2),F(1,4))),
        'mixed_arity':([((0,),(1,),2),((0,2),(0,1),1),((1,2),(1,0),1)],binary(F(1,3),F(1,2),F(2,5))),
        'rank_three':([((0,1,2),(1,0,1),1),((1,2,3),(0,0,1),2)],binary(F(3,5),F(1,2),F(2,7),F(4,9))),
        'ternary':([((0,1),(0,2),1),((0,2),(1,1),2)],
                   {0:[F(1,2),F(1,3),F(1,6)],1:[F(1,3)]*3,2:[F(1,4),F(1,2),F(1,4)]})
    }


def certified_pauli_star(m,k):
    """Exact outward dyadic enclosures certify integer quantiles for a uniform three-axis star."""
    from functools import lru_cache
    scale=1<<144
    def power_interval(num,den):
        low,high=num*scale//den,(num*scale+den-1)//den
        lo=hi=scale
        a=m
        while a:
            if a&1:
                lo,hi=lo*low//scale,(hi*high+scale-1)//scale
            low,high=low*low//scale,(high*high+scale-1)//scale
            a//=2
        return lo,min(scale,hi)

    @lru_cache(None)
    def private(h,all_words):
        den=3**h
        tail=bin_tail_num(h,k,1,3)
        if not all_words:
            return power_interval(den-tail,den)
        if h<3*k:
            return 0,0
        both=sum(comb(h,i)*comb(h-i,j) for i in range(k) for j in range(k))
        return power_interval(den-3*tail+3*both,den)

    @lru_cache(None)
    def twin(h,side):
        # The two remaining core classes. Weights already carry one factor scale each.
        value=0
        coefficient=1
        for i in range(h+1):
            value+=coefficient*private(i,True)[side]*private(h-i,True)[side]
            coefficient=coefficient*(h-i)//(i+1)
        return value

    @lru_cache(None)
    def cdf(n,all_words):
        denom=3**n*(scale**3 if all_words else scale)
        numer=[0,0]
        coefficient=1
        for h in range(n+1):
            for side in (0,1):
                remaining=twin(n-h,side) if all_words else 2**(n-h)
                numer[side]+=coefficient*private(h,all_words)[side]*remaining
            coefficient=coefficient*(n-h)//(h+1)
        return F(numer[0],denom),F(numer[1],denom)

    out={}
    for all_words,mode in [(False,'one'),(True,'all')]:
        result={}
        for num,den in [(1,20),(1,2),(19,20)]:
            target=F(num,den)
            lo,hi=0,3*pivot(m,k,F(1,3))
            while cdf(hi,all_words)[0]<target:
                hi=hi+max(50,hi//4)
            while hi-lo>1:
                n=(lo+hi)//2
                a,b=cdf(n,all_words)
                if a>=target:
                    hi=n
                else:
                    assert b<target
                    lo=n
            assert cdf(hi-1,all_words)[1]<target<=cdf(hi,all_words)[0]
            result[str(target)]=hi
        out[mode]=result
    return out


def verify():
    exact={}
    for name,(req,ps) in fixtures().items():
        entries=[]
        for n in range(0,3 if name=='rank_three' else 5):
            actual=miss_exact(req,ps,n)
            cap=packing(req,ps,n)
            assert 0<=actual<=cap<=1
            if entries:
                assert cap<=F(entries[-1]['packing']) and actual<=F(entries[-1]['failure'])
            entries.append({'n':n,'failure':str(actual),'packing':str(cap)})
        exact[name]=entries
    sunflower={}
    for core,petal,m,k,ncs,nps in [(2,2,2,1,1,1),(2,2,2,1,2,2),(2,2,2,2,1,1),
                                    (2,2,2,2,2,2),(1,3,2,2,1,3),(3,3,2,1,3,1)]:
        key=','.join(map(str,(core,petal,m,k,ncs,nps)))
        vals=[flower_success(m,k,n,core,petal,ncs,nps) for n in range(13)]
        assert all(a<=b for a,b in zip(vals,vals[1:]))
        sunflower[key]=list(map(str,vals))
    pivots={}
    for m in [10**3,10**6,10**12]:
        pivots[str(m)]={str(k):pivot(m,k,F(1,3)) for k in [1,ceil(log(m)),ceil(log(m)**2)]}
    checks=0
    for p in [1/3,1/4,0.09]:
        for i in range(1,100):
            z=p*p*i/100
            assert 2*kl(p-(p*p-z),p) < kl(z,p*p)
            checks+=1
    p=0.5
    assert 2*kl(p-.001,p)>kl(p*p-.001,p*p)
    gg=graph_threshold([(0,1,2),(1,2,2),(0,2,2),(3,4,5),(3,5,5),(5,3,2)],3)
    assert sum(x['edges'] for x in gg['buckets'])==5
    benchmarks={','.join(map(str,(s,h,k))):bucket_threshold(s,h,k,1/3)
                for s,h in [(64,1),(150,2),(1000,10),(10**6,1),(10**6,4),(10**6,10**6)] for k in (1,14,100)}
    return {'fixtures':exact,'sunflower_success':sunflower,'pivots':pivots,'curvature_tests':checks,
            'sample_graph':gg,'bucket_benchmarks':benchmarks,'million_star_quantiles':certified_pauli_star(10**6,14)}


def load_instance(path):
    data=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    ps={v:[F(str(x)) for x in law] for v,law in enumerate(data['probabilities'])}
    sizes={len(law) for law in ps.values()}
    if len(sizes)!=1 or min(sizes)<2 or any(sum(law)!=1 or min(law)<0 for law in ps.values()):
        raise ValueError('probability rows must sum to one on a common alphabet and be nonnegative')
    joined={}
    for item in data['requirements']:
        vs,syms,k=item['sites'],item['symbols'],item['hits']
        if not vs or len(vs)!=len(syms) or len(set(vs))!=len(vs) or type(k) is not int or k<1:
            raise ValueError('each requirement needs distinct sites, one symbol per site, and positive integer hits')
        pairs=sorted(zip(vs,syms))
        if any(type(v) is not int or v not in ps or type(a) is not int or not 0<=a<len(ps[v]) for v,a in pairs):
            raise ValueError('invalid site or symbol')
        if any(not 0<ps[v][a]<1 for v,a in pairs):
            raise ValueError('each required symbol must have probability strictly between zero and one')
        key=tuple(v for v,a in pairs),tuple(a for v,a in pairs)
        joined[key]=max(k,joined.get(key,0))
    if not joined:
        raise ValueError('at least one requirement is needed')
    return [(v,a,k) for (v,a),k in joined.items()],ps


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    inputs=parser.add_mutually_exclusive_group()
    inputs.add_argument('--edge-quotas',help='JSON array [[u,v,required_hits],...]')
    inputs.add_argument('--instance',help='JSON file with probabilities and requirements for a finite exact packing bound')
    parser.add_argument('--rounds',type=int,help='number of rows for --instance')
    parser.add_argument('--q',type=int,default=3)
    args=parser.parse_args()
    if args.instance:
        if args.rounds is None or args.rounds<0:
            parser.error('--instance requires nonnegative --rounds')
        req,ps=load_instance(args.instance)
        answer={'rounds':args.rounds,'requirements':len(req),'failure_upper':str(packing(req,ps,args.rounds))}
    elif args.rounds is not None:
        parser.error('--rounds requires --instance')
    elif args.edge_quotas:
        answer=graph_threshold(json.loads(args.edge_quotas),args.q)
    else:
        answer=verify()
    print(json.dumps(answer,ensure_ascii=False,sort_keys=True,indent=2))

