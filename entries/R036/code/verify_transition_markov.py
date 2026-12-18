"""Exact cyclic-type covering bounds for stationary, positive finite-state Markov sites.
Requires Python 3.9+ and the bundled verify_overlap_profile.py / verify_independence_predicates.py.
All computations use rational arithmetic. Small explicit instances only in this reference code.
"""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path

from verify_overlap_profile import packing_simplex
from verify_independence_predicates import obstruction_cover


def stationary(T):
    """Solve pi*T=pi, sum(pi)=1 by exact elimination."""
    d=len(T)
    M=[[T[j][i]-int(j==i) for j in range(d)]+[F(0)] for i in range(d-1)]
    M.append([F(1)]*(d+1))
    for j in range(d):
        pivot=next(k for k in range(j,d) if M[k][j])
        M[j],M[pivot]=M[pivot],M[j]
        t=M[j][j]; M[j]=[v/t for v in M[j]]
        for i in range(d):
            if i!=j:
                z=M[i][j]; M[i]=[a-z*b for a,b in zip(M[i],M[j])]
    pi=tuple(row[-1] for row in M)
    assert sum(pi)==1 and min(pi)>0 and all(sum(pi[j]*T[j][i] for j in range(d))==pi[i] for i in range(d))
    return pi


def decode(data):
    trans=[tuple(tuple(F(str(v)) for v in row) for row in mat) for mat in data["transitions"]]
    if not trans: raise ValueError("at least one site required")
    q=len(trans[0])
    if q<2 or any(len(t)!=q or any(len(row)!=q or min(row)<=0 or sum(row)!=1 for row in t) for t in trans):
        raise ValueError("all transitions must be positive square stochastic matrices of the same dimension")
    pi=[stationary(t) for t in trans]
    quotas={}
    for item in data["requirements"]:
        e=item["sites"]; k=item["hits"]
        if not e or len(set(e))!=len(e) or any(type(i)!=int or not 0<=i<len(trans) for i in e) or type(k)!=int or k<=0:
            raise ValueError("invalid support or quota")
        order=sorted(range(len(e)),key=e.__getitem__)
        if not item["allowed"] or any(len(a)!=len(e) or any(type(c)!=int or not 0<=c<q for c in a) for a in item["allowed"]):
            raise ValueError("invalid local predicate")
        A=frozenset(tuple(a[j] for j in order) for a in item["allowed"])
        key=(tuple(e[j] for j in order),A)
        quotas[key]=max(k,quotas.get(key,0))
    if not quotas: raise ValueError("no requirements")
    return pi,trans,[(e,A,k) for (e,A),k in quotas.items()]


def chain(pi,trans,e):
    words=list(product(range(len(pi[0])),repeat=len(e)))
    probs=[prod(pi[v][z] for v,z in zip(e,x)) for x in words]
    T=[[prod(trans[v][a][b] for v,a,b in zip(e,x,y)) for y in words] for x in words]
    return words,probs,T


def ix(word,base):
    a=0
    for c in word: a=a*base+c
    return a


def incr(hist,i):
    return hist[:i]+(hist[i]+1,)+hist[i+1:]


def cyclic_dp(ps,T,n,L):
    """DP tracks first and last L-1 letters and closes the L-1 wraparound windows."""
    d=len(ps)
    assert 1<=L<=n
    zero=(0,)*(d**L); part={}
    for x,p in enumerate(ps):
        b=(x,) if L>1 else ()
        part[b,b,x,(incr(zero,x) if L==1 else zero)]=p
    for _ in range(1,n):
        nxt=defaultdict(F)
        for (first,tail,last,h),pr in part.items():
            for x,rr in enumerate(T[last]):
                word=tail+(x,)
                nh=incr(h,ix(word,d)) if len(word)==L else h
                nf=first+(x,) if len(first)<L-1 else first
                nt=word[-(L-1):] if L>1 else ()
                nxt[nf,nt,x,nh]+=pr*rr
        part=nxt
    out=defaultdict(F)
    for (first,tail,last,h),pr in part.items():
        for x in first:
            u=tail+(x,)
            h=incr(h,ix(u,d)); tail=u[1:]
        out[h]+=pr
    assert sum(out.values())==1 and all(sum(h)==n for h in out)
    return dict(out)


def enumerate_raw(ps,T,n,L):
    d=len(ps); out=defaultdict(F)
    for path in product(range(d),repeat=n):
        h=[0]*(d**L)
        for i in range(n):
            h[ix([path[(i+j)%n] for j in range(L)],d)]+=1
        out[tuple(h)]+=ps[path[0]]*prod(T[x][y] for x,y in zip(path,path[1:]))
    return dict(out)


def length(n,q,r):
    # floor(log_{q^r}(floor(log2(n+2)))), clamped to [1,n].
    y=(n+2).bit_length()-1; d=q**r; L=0
    while y>=d: y//=d; L+=1
    return max(1,min(L,n))


def packing(decoded,n,L=None):
    pi,T,req=decoded
    if not n:return F(1)
    q=len(pi[0]); R=max(len(e) for e,_,_ in req)
    L=length(n,q,R) if L is None else L
    if not 1<=L<=n: raise ValueError("window must lie between 1 and number of rounds")
    scopes={}; capacities={}; rows=defaultdict(list); col=0
    def local(e):
        if e not in scopes:
            w,ps,P=chain(pi,T,e)
            scopes[e]=w,cyclic_dp(ps,P,n,L)
        return scopes[e]
    for e,A,k in req:
        w,dist=local(e); r=len(e); d=len(w); ws=list(product(range(d),repeat=L))
        faces=[]
        for z in range(1,r+1):
            for I in combinations(range(r),z):
                uu=tuple(e[i] for i in I); w2,cap=local(uu)
                mapping=[ix([x[i] for i in I],q) for x in w]
                bins=[ix([mapping[x] for x in slot],len(w2)) for slot in ws]
                faces.append((I,uu,cap,len(w2)**L,bins))
        active=[j for j,s in enumerate(ws) if w[s[0]] in A]
        for h in dist:
            if sum(h[i] for i in active)>=k: continue
            for I,uu,cap,dest,bins in faces:
                ph=[0]*dest
                for a,b in zip(h,bins):ph[b]+=a
                ph=tuple(ph); key=(r,I,uu,ph)
                rows[key].append(col); capacities[key]=cap[ph]
            col+=1
    return min(F(1),packing_simplex(rows.values(),[capacities[k] for k in rows],col)) if col else F(0)


def failure(decoded,n):
    pi,T,req=decoded
    if n==0:return F(1)
    w,ps,P=chain(pi,T,tuple(range(len(T))))
    good=[[tuple(x[i] for i in e) in A for e,A,k in req] for x in w]
    K=tuple(k for _,_,k in req)
    cur={(i,tuple(int(a) for a in row)):ps[i] for i,row in enumerate(good)}
    for _ in range(1,n):
        nxt=defaultdict(F)
        for (i,h),mass in cur.items():
            for j,row in enumerate(good):
                g=tuple(min(k,x+z) for x,z,k in zip(h,row,K))
                nxt[j,g]+=mass*P[i][j]
        cur=nxt
    return sum(p for (i,h),p in cur.items() if h!=K)


def threshold(decoded):
    pi,T,req=decoded; q=len(pi[0]); K=max(k for _,_,k in req)
    if K>(len(req)+1).bit_length()**2:
        return {"method":"large_quota","scale":str(max(F(k)/sum(prod(pi[i][a] for i,a in zip(e,x)) for x in A) for e,A,k in req))}
    _,cover=obstruction_cover(q,req)
    H=K+(len(cover)+1).bit_length(); cap=F(1,(H+1)**2)
    n=K
    while packing(decoded,n)>cap:n+=1
    return {"method":"first_cyclic_packing_cutoff","scale":n,"H":H,"forcing_sites":cover,"cutoff":str(cap)}


def fixtures():
    t=[["3/4","1/4"],["1/3","2/3"]]
    s=[["2/5","3/5"],["4/5","1/5"]]
    a={"sites":[0,1],"hits":1,"allowed":[[0,1],[1,0],[1,1]]}
    b={"sites":[0,2],"hits":1,"allowed":[[0,1],[1,0],[1,1]]}
    return {"heterogeneous_or_star":{"transitions":[t,s,t],"requirements":[a,b]},
            "overlap_quota":{"transitions":[s,t],"requirements":[{"sites":[0],"hits":2,"allowed":[[1]]},{"sites":[0,1],"hits":1,"allowed":[[1,0]]}]},
            "tautology":{"transitions":[s],"requirements":[{"sites":[0],"hits":3,"allowed":[[0],[1]]}]},
            "duplicate_relations":{"transitions":[s,t],"requirements":[{"sites":[1,0],"hits":1,"allowed":[[1,0]]},{"sites":[0,1],"hits":2,"allowed":[[0,1]]}]}}


def masked_snapshot_test():
    # Two binary pairs and two rounds. Add independent next offsets and
    # a fair regeneration indicator. Also count the unrefreshed schedule.
    from collections import Counter
    from decimal import Decimal, localcontext
    from math import comb
    good={}
    for mode in ("static","refresh"):
        snaps=[Counter(),Counter()]
        faces={I:Counter() for d in (1,2,3) for I in combinations(range(4),d)}
        hits=0; total=0
        for bits in product(range(2),repeat=(8 if mode=="static" else 11)):
            h0,h1,z0,z1,u00,u01,u10,u11=bits[:8]
            j0,j1=(bits[9:] if mode=="refresh" and bits[8] else (h0,h1))
            xx=((u00,u00^h0^z0,u01,u01^h1^z0),(u10,u10^j0^z1,u11,u11^j1^z1))
            for t,row in enumerate(xx):snaps[t][row]+=1
            for I,c in faces.items():c[tuple(row[i] for row in xx for i in I)]+=1
            hits+=int(all(any(row[2*i]==row[2*i+1]==0 for row in xx) for i in (0,1)))
            total+=1
        assert all(len(c)==16 and set(c.values())=={total//16} for c in snaps)
        assert all(len(c)==4**len(I) and set(c.values())=={total//(4**len(I))} for I,c in faces.items())
        good[mode]={"hidden_outcomes":total,"uniform_snapshots":len(snaps),"independent_trajectory_projections":len(faces),"two_round_success":str(F(hits,total))}
    assert good["static"]["two_round_success"]=="25/128" and good["refresh"]["two_round_success"]=="99/512"
    good["independent_two_round_success"]=str((1-F(3,4)**2)**2)
    with localcontext() as ctx:
        ctx.prec=48
        two=Decimal(2); s=Decimal(0)
        for L in range(1,65):
            v=sum(-Decimal(comb(L,c))*((two**(-c)+two**(c-L))/two).ln() for c in range(L+1))/(two**L)
            s+=v/two**(L+1)
        good["refresh_rate_64"]=format(s,".12f")
        good["refresh_log_m_coefficient"]=format(1/s,".12f")
        good["rate_truncation_error_bound"]=str(two.ln()*33/two**64)
        assert Decimal("0.29245290")<s<Decimal("0.29245291")
    return good


def verify():
    cases=fixtures(); out={}; checks=0; histograms=0
    for name,data in cases.items():
        de=decode(data); pi,T,req=de; rec=[]
        for e in sorted({e for e,_,_ in req}):
            w,ps,P=chain(pi,T,e)
            for n in range(1,5):
                for L in range(1,min(3,n)+1):
                    dist=cyclic_dp(ps,P,n,L)
                    assert dist==enumerate_raw(ps,P,n,L)
                    checks+=1; histograms+=len(dist)
        for n in range(1,5):
            f=failure(de,n); bounds={}
            for L in range(1,min(n,2)+1):
                cap=packing(de,n,L)
                assert f<=cap<=1
                bounds[str(L)]=str(cap)
            rec.append({"n":n,"exact_failure":str(f),"packing":bounds})
        out[name]=rec
    return {"cases":out,"masked_snapshots":masked_snapshot_test(),"cyclic_distributions_checked":checks,"nonzero_cyclic_cells_checked":histograms,
            "small_threshold":threshold(decode(cases["heterogeneous_or_star"]))}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--instance"); ap.add_argument("--rounds",type=int); ap.add_argument("--window",type=int)
    ap.add_argument("--threshold",action="store_true")
    opt=ap.parse_args()
    if opt.instance:
        de=decode(json.loads(Path(opt.instance).read_text(encoding="utf-8-sig")))
        if opt.rounds is not None and opt.rounds<0:ap.error("rounds must be nonnegative")
        if opt.rounds is None and not opt.threshold:ap.error("provide rounds or threshold")
        ret=threshold(de) if opt.threshold else {}
        if opt.rounds is not None:ret["failure_upper"]=str(packing(de,opt.rounds,opt.window))
    else:ret=verify()
    print(json.dumps(ret,ensure_ascii=False,indent=2,sort_keys=True))
