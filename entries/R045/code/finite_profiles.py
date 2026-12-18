"""Exact terminal moduli for pairwise coprime site sizes. Python 3.10+, standard library."""
import argparse
from math import gcd,prod
import json


def powers(x):
    if type(x)!=int or x<1:
        raise ValueError('positive integer required')
    ans={}
    p=2
    while p*p<=x:
        while x%p==0:
            ans[p]=ans.get(p,0)+1
            x//=p
        p+=1 if p==2 else 2
    if x>1:
        ans[x]=1
    return ans


def validate(q):
    if not q:
        raise ValueError('empty profile')
    acc=1
    for x in q:
        if type(x)!=int or x<1 or gcd(x,acc)!=1:
            raise ValueError('require pairwise coprime positive site sizes')
        acc*=x
    return acc


def select(r):
    sets=[list(powers(x)) for x in r]
    t=sum(map(len,sets))
    return next((i for i,U in enumerate(sets) if 3<=len(U)<=t-3),None)


def profile(q):
    n=validate(q)
    f=[powers(x) for x in q]
    sizes=[len(x) for x in f]
    piv=select(q)
    stops=[n]
    if piv is not None:
        pairs=[a for v in f for a in v.items()]
        ds=[1]
        for p,e in pairs:
            ds=[u*p**k for k in range(e+1) for u in ds]
        for d in ds:
            if d!=n and select([x//gcd(x,d) for x in q]) is not None:
                stops.append(d)
    return dict(q=q,period=n,supports=sizes,guaranteed=(piv is None),terminals=sorted(stops))


def make(q,d):
    n=validate(q)
    if type(d)!=int or d<1 or n%d:
        raise ValueError('terminal must be a positive divisor')
    prefix=[gcd(x,d) for x in q]
    r=[x//z for x,z in zip(q,prefix)]
    i=select(r)
    if d!=n and i is None:
        raise ValueError('the proposed early terminal is impossible')
    if d==n:
        return dict(q=q,d=d,r=r,prefix=prefix,owner=None)
    U=list(powers(r[i]))[:3]
    V=sorted(p for j,x in enumerate(r) if i!=j for p in powers(x))[:3]
    dest=[next(j for j,x in enumerate(r) if x%p==0) for p in V]
    core=prod(U)*prod(V)
    h=[1]*len(q)
    h[i]=prod(U)
    for j,v in zip(dest,V):
        h[j]*=v
    old=[]; fresh=[]
    for x,base in zip(r,h):
        extra=x//base
        a=prod(p**e for p,e in powers(extra).items() if core%p==0)
        old.append(a)
        fresh.append(extra//a)
    assert prod(prefix)==d and d*core*prod(old)*prod(fresh)==n
    return dict(q=q,d=d,r=r,prefix=prefix,owner=i,U=U,V=V,receivers=dest,core=core,
                base=h,old=old,fresh=fresh)


def symbol(m,j,t):
    # Evaluate in O(number of sites) word operations, for signed integer time.
    d=m['d']; pref=m['prefix'][j]
    x=t%pref
    i=m['owner']
    if i is None:
        return x
    z=t//d
    U=m['U']; V=m['V']
    hi=[]; lo=[]
    for u,v in zip(U,V):
        a,b=divmod(z%(u*v),u)
        hi.append(a); lo.append(b)
    code=0
    if j==i:
        # The switched line is identifiable from its two unchanged high indices.
        for l,u in enumerate(U):
            switched=hi[(l+1)%3]==0 and hi[(l+2)%3]==1
            code=code*u+(lo[l]-int(switched))%u
        bit=int(hi[0]==0)
    else:
        for a,v,dest in zip(hi,V,m['receivers']):
            if j==dest:
                code=code*v+a
        bit=int(lo[0]==0)
    e=m['old'][j]; f=m['fresh'][j]
    code=code*e+(z//m['core'])%e
    code=code*f+(z-bit)%f
    return x+pref*code


def expand(m):
    n=prod(m['q'])
    words=[[symbol(m,i,t) for t in range(n)] for i in range(len(m['q']))]
    phases=[(i*179+97)*(-1)**i-n for i in range(len(m['q']))]
    time=n//2+13
    return dict(alphabets=m['q'],words=words,phases=phases,
                settings=[symbol(m,i,time+a) for i,a in enumerate(phases)],stop=m['d'])


SAMPLES=[[1],[6,35,143],[30,7,11,13],[30,1001],[60,7,11,13],[30,7,11,13,17],
         [60,119,11,13],[42,25,11,13],[12,175,1573],[72,35,143],[30,77,13,17,19],[360,539,13,17,19]]
CASES=[([1],1),([6,35,143],30030),([30,7,11,13],1),([30,1001],1),
       ([60,7,11,13],1),([60,7,11,13],2),([30,7,11,13,17],1),
       ([30,7,11,13,17],7),([60,119,11,13],1),([60,119,11,13],34),
       ([30,1,1001],1),([1001,30],1)]


def report():
    return dict(profiles=[profile(q) for q in SAMPLES],examples=[make(q,d) for q,d in CASES])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sizes',nargs='*',type=int)
    parser.add_argument('--stop',type=int)
    parser.add_argument('--expand',action='store_true',help='write full periodic words, O(kN) space')
    args=parser.parse_args()
    if args.stop is not None:
        item=make(args.sizes,args.stop)
        if args.expand:
            item=expand(item)
    elif args.expand:
        parser.error('--expand requires --stop')
    elif args.sizes:
        item=profile(args.sizes)
    else:
        item=report()
    print(json.dumps(item,separators=(',',':')))
