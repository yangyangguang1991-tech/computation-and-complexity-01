"""Terminal sets and explicit clocks with optional ownership of every prime-power level."""
from math import prod
from itertools import combinations
from collections import Counter
import argparse,json
from period_divisors import factors,divisors


def inputs(q,owners=None):
    if not q or any(type(x)!=int or x<1 for x in q):
        raise ValueError('supply positive alphabet sizes')
    n=prod(q)
    d={p:[i for i,x in enumerate(q) for j in range(factors(x).get(p,0))] for p in factors(n)}
    if owners is None:
        return n,d
    ov={int(p):v for p,v in owners.items()}
    if (set(ov)!=set(d) or any(not isinstance(v,list) or
        any(type(i)!=int for i in v) or Counter(v)!=Counter(d[p]) for p,v in ov.items())):
        raise ValueError('level ownership conflicts with alphabets')
    return n,{p:ov[p][:] for p in d}


def side(q,d,owners=None):
    n,t=inputs(q,owners)
    if type(d)!=int or d<1 or n%d:
        raise ValueError('stop must divide period')
    if d==n:
        return -1
    e=factors(d)
    z=factors(n//d)
    for i in range(len(q)):
        if owners is None:
            a={p for p in z if q[i]%p==0}
            b={p for p in z if n//q[i]%p==0}
            if min(len(a),len(b))>=3 and len(a|b)+sum(z[p]>1 for p in a&b)>=6:
                return i
        else:
            a={p for p in z if t[p][e.get(p,0)]==i}
            b={p for p in z if any(j!=i for j in t[p][e.get(p,0):])}
            if min(len(a),len(b))>=3:
                return i
    return None


def profile(q,owners=None):
    n,v=inputs(q,owners)
    stops=[d for d in divisors(n) if side(q,d,owners) is not None]
    return dict(q=q,period=n,pi=v if owners is not None else None,
                terminals=stops,universal=stops==[n])


def plan(q,d,owners=None):
    n,pi=inputs(q,owners)
    i=side(q,d,owners)
    if i is None:
        raise ValueError('unattainable stop')
    e=factors(d); z=factors(n//d)
    if i!=-1 and owners is None:
        a=[p for p in z if i in pi[p]]
        b=[p for p in z if any(j!=i for j in pi[p])]
        left,right=next((u,v) for u in combinations(a,3) for v in combinations(b,3)
                        if all(z[p]>=2 for p in set(u)&set(v)))
        for p in z:
            pool=pi[p][:]
            pin=[]
            if p in left:
                pool.remove(i);pin.append(i)
            if p in right:
                pin.append(pool.pop(next(k for k,x in enumerate(pool) if x!=i)))
            h=e.get(p,0)
            pi[p]=pool[:h]+pin+pool[h:]
    blocks=[]; covered={}
    if i!=-1:
        a={p for p in z if pi[p][e.get(p,0)]==i}
        b={p for p in z if any(j!=i for j in pi[p][e.get(p,0):])}
        shared=sorted(a&b)[:3]
        for p in shared:
            row=pi[p][e.get(p,0):]
            k=next(h for h,x in enumerate(row) if x!=i)
            blocks.append([p**k,p,row[k]])
            covered[p]=k+1
        need=3-len(shared)
        for u,v in zip(sorted(a-b)[:need],sorted(b-a)[:need]):
            blocks.append([u,v,pi[v][e.get(v,0)]])
            covered[u]=covered[v]=1
        assert len(blocks)==3 and prod(u*v for u,v,j in blocks)==prod(p**k for p,k in covered.items())
    prefix=[[] for x in q]; rest=[[] for x in q]
    for p,row in pi.items():
        h=e.get(p,0)
        for k,j in enumerate(row):
            if k<h:
                prefix[j].append([p,p**k])
            elif k-h>=covered.get(p,0):
                rest[j].append([p,p**(k-h)])
    return dict(q=q,n=n,stop=d,pi=pi,leader=i,blocks=blocks,prefix=prefix,rest=rest)


def symbol(m,j,t):
    value=0
    for p,w in m['prefix'][j]:
        value=value*p+(t//w)%p
    if m['leader']==-1:
        return value
    z=t//m['stop']
    a=m['blocks']
    hi=[z//u%v for u,v,k in a]
    if m['leader']==j:
        for l,(u,v,k) in enumerate(a):
            shifted=(hi[(l+1)%3]==0 and hi[(l+2)%3]==1)
            value=value*u+(z-int(shifted))%u
        bit=int(hi[0]==0)
    else:
        for h,(u,v,k) in zip(hi,a):
            if k==j:
                value=value*v+h
        bit=int(z%a[0][0]==0)
    for p,w in m['rest'][j]:
        value=value*p+((z-bit)%p if w==1 else z//w%p)
    return value


def expand(m):
    n=m['n']; q=m['q']
    words=[[symbol(m,j,t) for t in range(n)] for j in range(len(q))]
    a=[(-1)**i*(3*n+179*i+43) for i in range(len(q))]
    y=[symbol(m,j,h+n//2-19) for j,h in enumerate(a)]
    return dict(alphabets=q,words=words,phases=a,settings=y,pi=m['pi'],stop=m['stop'])


CASES=[
([1],1,{}),
([6,35,143],30030,None),
([30,30],1,None),
([30,30],900,{2:[0,1],3:[1,0],5:[0,1]}),
([30,2,3,5],1,None),
([60,30],1,{2:[0,0,1],3:[0,1],5:[0,1]}),
([60,30],2,{2:[0,0,1],3:[0,1],5:[0,1]}),
([30,60],2,{2:[1,0,1],3:[0,1],5:[0,1]}),
([30,60],1,{2:[1,0,1],3:[1,0],5:[1,0]}),
([120,90],1,None),
([30,6,7],1,None),
([42,10,11],1,None),
([30,7,11,13],1,None),
([60,6,10,1],4,None),
([30,14,105],1,{2:[0,1],3:[0,2],5:[0,2],7:[2,1]}),
([60,63,35],1,None),
([84,30,55],2,None)
]


def report():
    qs=sorted({tuple(q) for q,d,pi in CASES}|{(150,294),(6,6,25),(6,10,15),(12,15,35),(6,35,143),(60,30,7)})
    rows=[profile(list(q)) for q in qs]
    fixed=[profile(q,pi) for q,d,pi in CASES if pi is not None]
    return dict(profiles=rows,fixed=fixed,examples=[plan(q,d,pi) for q,d,pi in CASES])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sizes',nargs='*',type=int)
    parser.add_argument('--pi',help='comma-separated prime:site.site... with zero-based sites; e.g. 2:0.1,3:1.0,5:0.1')
    parser.add_argument('--stop',type=int)
    parser.add_argument('--expand',action='store_true')
    args=parser.parse_args()
    pi=None
    if args.pi:
        pi={}
        for term in args.pi.split(','):
            p,v=term.split(':')
            if int(p) in pi:
                parser.error('repeated prime')
            pi[int(p)]=[int(x) for x in v.split('.')]
    if args.stop is not None:
        obj=plan(args.sizes,args.stop,pi)
        if args.expand:
            obj=expand(obj)
    elif args.expand:
        parser.error('--expand requires a stop')
    elif args.sizes or pi is not None:
        obj=profile(args.sizes,pi)
    else:
        obj=report()
    print(json.dumps(obj,separators=(',',':')))
