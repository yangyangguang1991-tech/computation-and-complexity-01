"""Dimension-sixteen appendix. Exact coordinate and coefficient checks."""
from itertools import combinations, product
from collections import defaultdict,Counter
from math import comb, prod
from functools import reduce
from operator import xor
from json import dumps

def masks(n,k):
    return [sum(1<<i for i in bits) for bits in combinations(range(n),k)]

def labels(mask):
    return [i for i in range(16) if mask>>i&1]

def plane(mask):
    return mask.bit_count()==4 and reduce(xor,labels(mask),0)==0

def direction(mask):
    ix=labels(mask)
    return frozenset(j^ix[0] for j in ix)

def sign(a,b):
    assert (a&b)==0
    return (-1)**sum(1 for i in labels(a) for j in labels(b) if i>j)

def theta():
    flats=[sum(1<<i for i in range(16) if (i&x).bit_count()%2==y)
           for x,y in product(range(1,16),range(2))]
    assert len(set(flats))==30 and all(F.bit_count()==8 for F in flats)
    counts={}
    for r in range(1,5):
        rows=masks(16,r)
        vals=Counter()
        parts=defaultdict(list)
        for F in flats:
            for a in rows:
                if a&F==a:parts[F^a].append((a,sign(a,F^a)))
        for z in parts.values():
            for (a,t),(b,u) in product(z,repeat=2):vals[a,b]+=t*u
        expected=Counter()
        for a in rows:expected[a,a]=(0,15,7,3,1)[r]
        if r==4:
            groups=defaultdict(list)
            for a in rows:
                if plane(a):groups[direction(a)].append(a)
            assert len(groups)==35 and all(len(v)==4 for v in groups.values())
            for g in groups.values():
                for a,b in product(g,repeat=2):expected[a,b]+=2
        assert vals==expected
        counts[str(r)]={'dimension':len(rows),'nonzero_entries':len(expected),
                        'integer_comparisons':len(rows)**2,'trace':sum(vals[a,a]for a in rows)}
        assert counts[str(r)]['trace']==30*comb(8,r)
    return counts

def odd():
    n=0
    for s in range(1,15,2):
        for M in range(21):
            S0=2*15-2*7
            S1=s*(2*7-2*3)
            S2=2*3*comb(s,2)-2*(comb(s,2)+2*M)
            assert 2*S2+(1-s)*S1+((s*s-1)//4)*S0==4*(s-1)-8*M
        for i in range(s+1):
            assert (i-(s-1)//2)*(i-(s+1)//2)>=0
            n+=1
    return n

def five():
    count=0
    sets=masks(8,4)
    for q in ('0166','0266','1166','1266','0256'):
        val=0
        for a in sets:
            v=prod(max(0,(a&((2<<i)-1)).bit_count()-k)for k,i in enumerate(map(int,q)))
            if q=='0256':
                rhs=sum(int(a<128 and a&1 and a>>j&1>0)*(1+int(a<64))for j in [1,2])
            else:
                rhs=2*sum(1 for j in range(int(q[0])+1) for k in range(int(q[1])+1)
                          if j!=k and a<128 and a>>j&1 and a>>k&1)
            assert v==rhs,(q,a,v,rhs)
            val+=v*plane(a)
            count+=1
        assert val=={'0166':4,'0266':8,'1166':8,'1266':16,'0256':7}[q]
    return count

def nine():
    ctr=0
    planes=[a for a in masks(9,4) if plane(a)]
    assert all(a<256 for a in planes)
    for j,r in enumerate((14,7,3,1)):
        for M in masks(8,j):
            assert sum(a&M==M for a in planes)==r
            ctr+=1
    return ctr

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    result=dict(marginals=theta(),odd_weights=odd(),coefficient_entries=five(),rank_nine_counts=nine())
    result['marginal_integer_comparisons']=sum(c['integer_comparisons']for c in result['marginals'].values())
    print(dumps(result,indent=2))