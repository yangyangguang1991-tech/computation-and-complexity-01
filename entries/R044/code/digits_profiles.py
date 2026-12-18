"""Fixed alphabets: rigorous sufficient tests and explicit witnesses. 'undetermined' is intentional."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from math import gcd,prod
import json
from digits_periods import analyze, factor
from digits_decode import solve


def test(q):
    if not q or any(type(x) is not int or x<=0 for x in q):
        raise ValueError("a nonempty vector of positive integer alphabets is required")
    n=prod(q)
    supports=[list(factor(x)) for x in q]
    if analyze(n)["all_calendars_decode"]:
        return "period",None
    if max(map(len,supports))<=2 and sum(len(t)>=2 for t in supports)<=1:
        return "one_mixed_pair",None
    for i,U in enumerate(supports):
        V=sorted({p for j,t in enumerate(supports) if j!=i for p in t})
        if len(U)>=3 and len(V)>=3:
            return "witness",i
    return "undetermined",None


def generate(q):
    kind,i=test(q)
    if kind!="witness":
        raise ValueError("the sufficient obstruction test does not apply")
    n=prod(q)
    U=list(factor(q[i]))[:3]
    V=list(factor(n//q[i]))[:3]
    V=[u if u in V else None for u in U]+[v for v in V if v not in U]
    V=[V[t] if V[t] is not None else V.pop() for t in range(3)]
    axes=[u*v for u,v in zip(U,V)]
    core=prod(axes)
    assert all(gcd(w,core//w)==1 for w in axes)
    assigned=[next(j for j,x in enumerate(q) if j!=i and x%v==0) for v in V]
    sizes=[1]*len(q)
    sizes[i]=prod(U)
    for j,v in zip(assigned,V):
        sizes[j]*=v
    extra=[x//s for x,s in zip(q,sizes)]
    d=prod(extra)
    assert d*core==n
    # One symbol of the distinguished site is a translate of the switched lattice.
    basis=[core//w*pow(core//w,-1,w) for w in axes]
    def crt(row):
        return sum(x*b for x,b in zip(row,basis))%core
    special=[None]*core
    for h in product(*(range(v) for v in V)):
        v=[u*t for u,t in zip(U,h)]
        for a in range(3):
            if h[(a+1)%3]==0 and h[(a+2)%3]==1:
                v[a]+=1
        for label,c in enumerate(product(*(range(u) for u in U))):
            pos=(crt(v)+crt(c))%core
            assert special[pos] is None
            special[pos]=label
    words=[]
    for j,x in enumerate(q):
        prefix_scale=prod(extra[:j])
        seq=[]
        for t in range(n):
            u=t//d
            sym=special[u] if i==j else 0
            for a,dest in enumerate(assigned):
                if j==dest:
                    sym=sym*V[a]+(u%axes[a])//U[a]
            seq.append(sym*extra[j]+(t//prefix_scale)%extra[j])
        assert len(set(seq))==x
        words.append(seq)
    phases=[(-1)**j*(10+13*j) for j in range(len(q))]
    t=n//3+11
    return dict(alphabets=q,words=words,phases=phases,settings=[w[(t+h)%n] for w,h in zip(words,phases)],
                owner=i,blocks=list(zip(U,V)),recipients=assigned,extra=extra,stop=d)


def report():
    # First, a normalized/unnormalized sanity check in the smaller group.
    A=list(range(6))
    B=list(range(1,36,6))
    assert Counter((i+j)%36 for i in A for j in B)==Counter(range(36))
    assert 1 in A and 1 in B and 0 not in B and gcd(36,*(b-1 for b in B))==6
    rows=[]
    for q in [[30,2,3,5],[30,6,7],[110,3,7,13],[42,10,11],
              [60,6,10,1],[6,3,5,5,2],[6,5,7,11,13],[6,35,143],[30,30]]:
        kind,_=test(q)
        row=dict(alphabets=q,period=prod(q),test=kind)
        if kind=="witness":
            obj=generate(q)
            report=solve(obj)
            assert report["feasible"] and report["query"]["modulus"]==obj["stop"]
            row.update(axes=obj["blocks"],stop=obj["stop"],extra=obj["extra"])
        rows.append(row)
    return dict(profiles=rows,normalization_control=dict(order=36,left=A,right=B,
                spans_with_origin=[1,1],gcd_of_right_differences=6))


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("sizes",type=int,nargs="*")
    cli.add_argument("--witness",action="store_true")
    args=cli.parse_args()
    if args.witness:
        data=generate(args.sizes)
    elif args.sizes:
        kind,site=test(args.sizes)
        data=dict(alphabets=args.sizes,test=kind,distinguished_site=site)
    else:
        data=report()
    print(json.dumps(data,separators=(",",":")))
