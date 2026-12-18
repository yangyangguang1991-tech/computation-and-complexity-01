"""Exact finite bounds and certificates for bounded local measurement predicates. Python 3.9+."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import argparse
import json

from verify_overlap_profile import packing_simplex, parts
from verify_fluctuation_multicover import bin_tail_num, certified_pauli_star


def words(q,r):
    return list(product(range(q),repeat=r))


def decode_instance(data):
    sites=[tuple(F(str(v)) for v in row) for row in data["probabilities"]]
    if not sites or len({len(row) for row in sites})!=1 or len(sites[0])<2:
        raise ValueError("a common alphabet of size at least two is required")
    if any(min(row)<=0 or sum(row)!=1 for row in sites):
        raise ValueError("each input law must be positive and sum to one")
    q=len(sites[0])
    quotas={}
    for item in data["requirements"]:
        e=item["sites"]
        if not e or len(set(e))!=len(e) or any(type(v) is not int or not 0<=v<len(sites) for v in e):
            raise ValueError("each scope must contain distinct valid sites")
        rank_order=sorted(range(len(e)),key=lambda i:e[i])
        k=item["hits"]
        if type(k) is not int or k<1 or not item["allowed"]:
            raise ValueError("a positive integer quota and a nonempty predicate are required")
        allowed=[]
        for a in item["allowed"]:
            if len(a)!=len(e) or any(type(v) is not int or not 0<=v<q for v in a):
                raise ValueError("invalid local word")
            allowed.append(tuple(a[i] for i in rank_order))
        key=tuple(e[i] for i in rank_order),frozenset(allowed)
        quotas[key]=max(k,quotas.get(key,0))
    if not quotas:
        raise ValueError("at least one predicate is required")
    return tuple(sites),[(e,A,k) for (e,A),k in quotas.items()]


def product_law(sites,e):
    probabilities=[]
    for v in product(*(sites[j] for j in e)):
        result=F(1)
        for factor in v:
            result*=factor
        probabilities.append(result)
    return probabilities


def type_mass(t,ps):
    res=factorial(sum(t))
    for c in t:
        res//=factorial(c)
    val=F(res)
    for c,p in zip(t,ps):
        val*=p**c
    return val


@lru_cache(None)
def maps(q,r):
    allwords=words(q,r)
    out=[]
    for s in range(1,r+1):
        for face in combinations(range(r),s):
            index={x:j for j,x in enumerate(words(q,s))}
            bucket=[index[tuple(x[i] for i in face)] for x in allwords]
            out.append((face,bucket,q**s))
    return out


def packing(sites,req,n):
    q=len(sites[0])
    rows=defaultdict(list)
    capacities={}
    column=0
    for e,A,k in req:
        r=len(e)
        local=words(q,r)
        active=[i for i,x in enumerate(local) if x in A]
        faces=[]
        for I,buckets,ncells in maps(q,r):
            u=tuple(e[i] for i in I)
            faces.append((I,u,buckets,ncells,product_law(sites,u)))
        for t in parts(n,len(local)):
            if sum(t[i] for i in active)>=k:
                continue
            for I,u,buckets,cells,ps in faces:
                projected=[0]*cells
                for i,v in enumerate(buckets):
                    projected[v]+=t[i]
                key=(r,I,u,tuple(projected))
                rows[key].append(column)
                if key not in capacities:
                    capacities[key]=type_mass(projected,ps)
            column+=1
    if not column:
        return F(0)
    return min(F(1),packing_simplex(rows.values(),[capacities[key] for key in rows],column))


def sufficient(q,e,A,C):
    """Whether some word on C forces the entire predicate."""
    I=tuple(j for j,v in enumerate(e) if v in C)
    counts=defaultdict(int)
    for a in A:
        counts[tuple(a[i] for i in I)]+=1
    return any(v==q**(len(e)-len(I)) for v in counts.values())


def certificate(q,req):
    vertices=sorted({v for e,_,_ in req for v in e})
    for s in range(len(vertices)+1):
        for candidate in combinations(vertices,s):
            C=set(candidate)
            if all(sufficient(q,e,A,C) for e,A,_ in req):
                return candidate
    raise AssertionError("full scope must certify every nonempty predicate")


def obstruction_cover(q,req):
    """Return a maximal disjoint family of obstruction sets and its vertex union."""
    seen=set()
    chosen=[]
    for e,A,_ in req:
        bad={frozenset(I) for h in range(len(e)+1) for I in combinations(e,h)
             if not sufficient(q,e,A,set(I))}
        for B in sorted(bad,key=lambda C:(-len(C),sorted(C))):
            if any((B|{u}) in bad for u in e if u not in B):
                continue
            edge=set(e)-B
            if seen.isdisjoint(edge):
                chosen.append(tuple(sorted(edge)))
                seen.update(edge)
    assert all(sufficient(q,e,A,seen) for e,A,_ in req)
    return chosen,sorted(seen)


def leading_threshold(sites,req):
    q=len(sites[0])
    K=max(k for _,_,k in req)
    if K>(len(req)+1).bit_length()**2:
        estimates=[]
        for e,A,k in req:
            prob=sum(p for a,p in zip(words(q,len(e)),product_law(sites,e)) if a in A)
            estimates.append(F(k,1)/prob)
        return {"method":"largest_mean_wait","leading_rounds":str(max(estimates))}
    _,cover=obstruction_cover(q,req)
    h=K+(len(cover)+1).bit_length()
    cutoff=F(1,(h+1)**2)
    lo,hi=K-1,K
    while packing(sites,req,hi)>cutoff:
        hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if packing(sites,req,mid)<=cutoff: hi=mid
        else: lo=mid
    return {"method":"exact_packing","leading_rounds":str(hi),
            "finite_failure_upper":str(cutoff),"forcing_sites":cover}


def quantile_strengths(m,k,Q,r,quantiles):
    out={}
    for D,mode in [(1,"one"),(Q,"all")]:
        def bad(n):
            f=F(bin_tail_num(n,k,1,Q),Q**n)
            return max(F(0),D*f-comb(D,2)*f*f),min(F(1),D*f)
        for u,n in quantiles[mode].items():
            t=F(u)
            def bounds(n,j):
                f,g=bad(n)
                even=j-(j%2)
                odd=j-(1-j%2)
                lower=sum((-1)**i*comb(m,i)*(g if i%2 else f)**i for i in range(odd+1))
                upper=sum((-1)**i*comb(m,i)*(f if i%2 else g)**i for i in range(even+1))
                return lower,upper
            j=1
            while j<30 and not (bounds(n-1,j)[1]<t<=bounds(n,j)[0]):
                j+=1
            assert j<30
            out[mode+"_"+u]={"rounds":n,"bonferroni_degree":j,"sufficient_site_strength":j*r}
    return out


def reference_failure(sites,req,n):
    # Inclusion-exclusion in the deficient requirements. For each intersection use a
    # truncated multivariate probability generating function of the exact hit mask.
    q=len(sites[0])
    latent=words(q,len(sites))
    row=list(zip(latent,product_law(sites,range(len(sites)))))
    total=F(0)
    for h in range(1,len(req)+1):
        for subset in combinations(req,h):
            pattern=defaultdict(F)
            for word,pr in row:
                x=tuple(int(tuple(word[v] for v in e) in A) for e,A,_ in subset)
                pattern[x]+=pr
            cur={(0,)*h:F(1)}
            for _ in range(n):
                nxt=defaultdict(F)
                for counts,p in cur.items():
                    for mask,c in pattern.items():
                        target=tuple(a+b for a,b in zip(counts,mask))
                        if all(t<k for t,(_,_,k) in zip(target,subset)):
                            nxt[target]+=p*c
                cur=nxt
            total+=(-1)**(h+1)*sum(cur.values(),F(0))
    return total


def fixtures():
    bit=[["1/2","1/2"]]*4
    def item(e,A,k): return {"sites":e,"allowed":A,"hits":k}
    OR=[[0,1],[1,0],[1,1]]
    XOR=[[0,1],[1,0]]
    return {
        "or_star":{"probabilities":bit,"requirements":[item([0,i],OR,1) for i in (1,2,3)]},
        "or_matching":{"probabilities":bit,"requirements":[item([0,1],OR,1),item([2,3],OR,1)]},
        "xor_conflict":{"probabilities":[["2/3","1/3"],["1/4","3/4"],["2/5","3/5"]],
                        "requirements":[item([1,0],XOR,2),item([1,2],[[0,0],[1,1]],1)]},
        "mixed":{"probabilities":bit,"requirements":[item([0],[[1]],2),item([1,2],OR,1),
                                                       item([2,3],[[1,1]],1)]},
        "ternary":{"probabilities":[["1/4","1/2","1/4"],["1/3"]*3],
                   "requirements":[item([0],[[1],[2]],2),item([1],[[0],[2]],1)]},
        "tautology":{"probabilities":bit[:2],"requirements":[item([0,1],words(2,2),3)]},
        "rank_three":{"probabilities":bit,"requirements":[item([0,1,2],[[0,0,1],[1,0,1],[1,1,0]],1),
                                                            item([0,1,3],[[0,0,1],[1,0,1]],1)]}
    }


def conditional_sum_success(q,r,m,n,k,all_words):
    # Conditional common syndrome is exactly a core of size q. Each private
    # alphabet has q**(r-1) words. Counts are exact integer occupancy coefficients.
    from verify_fluctuation_multicover import flower_success
    private=q**(r-1)
    return flower_success(m,k,n,q,private,q if all_words else 1,private if all_words else 1)


def private_occupancy(q,deficits,h):
    # Integer number of words, with one binomial convolution for each symbol.
    a=[1]+[0]*h
    for k in deficits:
        a=[sum(comb(l,z)*a[l-z] for z in range(k,l+1)) for l in range(h+1)]
    return F(a[h],q**h)


def shock_success(Q,m,n,k,D,alpha):
    ans=F(0)
    for counts in parts(n,Q+1):
        h,*common=counts
        deficits=[max(0,k-c) if i<D else 0 for i,c in enumerate(common)]
        weight=type_mass(counts,[1-alpha]+[alpha/Q]*Q)
        ans+=weight*private_occupancy(Q,deficits,h)**m
    return ans


def independent_quantiles(m,k,Q):
    # Bonferroni and negative association bound the one-block all-word failure.
    # Each outward dyadic round is performed with integers.
    scale=1<<160
    def power(x):
        p,q=x.as_integer_ratio()
        lo,hi=p*scale//q,(p*scale+q-1)//q
        a=b=scale
        left=m
        while left:
            if left&1:
                a,b=a*lo//scale,(b*hi+scale-1)//scale
            lo,hi=lo**2//scale,(hi**2+scale-1)//scale
            left//=2
        return F(a,scale),F(min(b,scale),scale)
    @lru_cache(None)
    def bounds(n,D):
        f=F(bin_tail_num(n,k,1,Q),Q**n)
        lower=max(F(0),1-D*f)
        upper=min(F(1),max(F(0),1-D*f+comb(D,2)*f*f))
        return power(lower)[0],power(upper)[1]
    out={}
    for D,mode in [(1,"one"),(Q,"all")]:
        result={}
        for t in [F(1,20),F(1,2),F(19,20)]:
            lo,hi=0,1
            while bounds(hi,D)[0]<t: hi*=2
            while hi-lo>1:
                mid=(lo+hi)//2
                if bounds(mid,D)[0]>=t: hi=mid
                else: lo=mid
            assert bounds(hi-1,D)[1]<t<=bounds(hi,D)[0]
            result[str(t)]=hi
        out[mode]=result
    return out


def verify():
    records={}
    for name,data in fixtures().items():
        sites,req=decode_instance(data)
        c=certificate(len(sites[0]),req)
        family,cover=obstruction_cover(len(sites[0]),req)
        assert len(family)<=len(c)<=len(cover)<=max(len(e) for e,A,k in req)*len(c)
        entries=[]
        for n in range(3 if name=="rank_three" else 5):
            fail=reference_failure(sites,req,n)
            cap=packing(sites,req,n)
            assert 0<=fail<=cap<=1
            if entries: assert cap<=F(entries[-1]["upper"])
            entries.append({"rounds":n,"failure":str(fail),"upper":str(cap)})
        records[name]={"certificate_sites":list(c),"maximal_matching":family,"values":entries}
    parity={}
    for q,r,m,limit in [(2,2,2,8),(3,2,2,12),(2,3,2,8)]:
        for k,all_words in [(1,False),(2,False),(1,True)]:
            key=",".join(map(str,(q,r,m,k,int(all_words))))
            parity[key]=[str(conditional_sum_success(q,r,m,n,k,all_words)) for n in range(limit+1)]
    rare={}
    for Q,m,k,D,limit in [(2,3,1,1,8),(2,2,2,2,9),(3,2,1,3,9)]:
        key=",".join(map(str,(Q,m,k,D)))
        rare[key]=[str(shock_success(Q,m,n,k,D,F(1,5))) for n in range(limit+1)]
    qq=independent_quantiles(10**6,14,9)
    return {"fixtures":records,"parity_success":parity,"broadcast_success":rare,
            "bonferroni_strengths":quantile_strengths(10**6,14,9,2,qq),
            "million_pairs":{"product":qq,
                             "three_wise":certified_pauli_star(10**6,14)}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance",help="JSON file with independent-input probabilities and local predicates")
    parser.add_argument("--rounds",type=int,help="finite nonnegative number of rounds for --instance")
    parser.add_argument("--threshold",action="store_true",help="compute the theorem's leading scale (exact small-instance LP)")
    parser.add_argument("--certificate",action="store_true",help="also find a smallest forcing-site set by exhaustive search")
    args=parser.parse_args()
    if args.instance:
        if args.rounds is not None and args.rounds<0: parser.error("--rounds must be nonnegative")
        if args.rounds is None and not args.threshold: parser.error("specify --rounds or --threshold")
        sites,req=decode_instance(json.loads(Path(args.instance).read_text(encoding="utf-8-sig")))
        out=leading_threshold(sites,req) if args.threshold else {}
        if args.rounds is not None: out.update(rounds=args.rounds,failure_upper=str(packing(sites,req,args.rounds)))
        if args.certificate: out["certificate_sites"]=list(certificate(len(sites[0]),req))
    elif args.rounds is not None or args.certificate or args.threshold:
        parser.error("--rounds, --certificate and --threshold require --instance")
    else:
        out=verify()
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

