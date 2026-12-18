"""Independent erasure pattern count, finite end cases, and witness for M=7.
Use the included binary_codes.json, never the design module.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
from fractions import Fraction
from pathlib import Path
import json
assert __debug__

def direct(table):
    # Independent of agreement/inclusion-exclusion. Enumerate the unerased positions.
    words=[int(w,2) for w in table]
    assert len(set(words))==len(words)
    n=len(table[0])
    h=[0]*(n+1)
    for S in range(1<<n):
        h[S.bit_count()]+=len(words)-len({w&S for w in words})
    return h

def score(M,cols):
    p=[0]*(len(cols)+1)
    pair=[]
    triple=[]
    inc=[]
    for size in range(2,M+1):
        for I in combinations(range(M),size):
            u=sum(len({(a>>i)&1 for i in I})==1 for a in cols)
            p[u]+=(-1)**size
            if size==2: pair.append(u)
            if size==3: triple.append(u)
    for k in range(len(cols)+1):
        inc.append(sum(v*comb(max(i-k,0),2) for i,v in enumerate(p)))
    return p,inc,pair,triple

def five():
    cases=[]
    # Independently transcribed normalized columns of (139) at n=10+r.
    base=[3,5,6,7,9,10,11,12,13,14]
    extra=[[],[3],[3,5,6,-7],[3,5,9],[3,5,9,14],[3,5,6,9,10],
           [3,5,6,9,10,12],[3,5,6,9,10,13,14],[3,3,5,6,9,10,13,14],base[:-1]]
    for r,e in enumerate(extra):
        t=base.copy()
        for a in e:
            if a>0:t.append(a)
            else:t.remove(-a)
        _,d,z,u=score(5,t)
        n=len(t)
        assert d[0]==comb(n,2)+(n*n+3)//4-n
        assert max(u)-min(u)<=2 and max(z)-min(z)<=2
        high=[]
        for k in range(min(z),max(z)-1):
            H=d[k]
            T=4*n-10*(k+1)
            nums=[10-i if (n-k-1)%2 else i for i in [0,4,6]]
            limit=min(max((T+i)//2,(3*T-i)//2) for i in nums)
            assert limit>=H
            N=n-k
            # if a triple is active, total pair cost is at least the balanced 3-way split
            # at n-k+4. Bound from below by half. n<=7 handled separately.
            assert sum(comb((N+4+i)//3,2) for i in range(3))>=2*H
            high.append([k-4,H,limit])
        cases.append([r,min(u)-1,max(u)-1,min(z)-4,max(z)-4,high])
    totals=[]
    for n in range(3,8):
        best=[10**9]*3
        count=0
        pairs=list(combinations(range(5),2))
        masks=[sum(1<<i for i in I) for l in [2,3,4] for I in combinations(range(5),l)]
        hits={c:[i for i,S in enumerate(masks) if c&S in (0,S)] for c in range(1,16)}
        for cols in combinations_with_replacement(range(1,16),n):
            y=[0]*25
            for c in cols:
                for j in hits[c]:y[j]+=1
            for k in range(3):
                best[k]=min(best[k],sum((1 if i<10 or i>=20 else -1)*comb(max(0,v-k),2) for i,v in enumerate(y)))
            count+=1
        target=score(5,extra[n])[1]
        assert count==comb(n+14,n) and best==target[:3] and not any(target[3:])
        totals.append([n,count,best])
    return cases,totals

def seven():
    fair=[i for i in range(128) if i.bit_count()==3]
    star=[i for i in fair if i&1]*2+[7,13,25,49,35]
    def hist(c):
        assert len(c)==35
        assert len({tuple(a>>i&1 for a in c) for i in range(7)})==7
        missed=sum(4-len({(x>>i&1,y>>i&1) for i in range(7)}) for x,y in combinations(c,2))
        p=score(7,c)[0]
        return missed,{i:v for i,v in enumerate(p) if v},sum(v*29**(35-i)*30**i for i,v in enumerate(p))
    a,b=hist(fair),hist(star)
    assert (a[0],b[0])==(70,50) and a[2]>b[2]
    return dict(n=35,fair=a,star=b,gap_numerator=a[2]-b[2],denominator=7*30**35)

def main():
    d=json.loads(Path(__file__).with_name('binary_codes.json').read_bytes())
    count=erased=0
    for case in d['cases']:
        M=case['M'];n=case['n']
        for name,c in case['designs'].items():
            if n>10 and (M,n)!=(6,17):continue
            h=direct(c['codewords'])
            num=sum(b*3**(n-j) for j,b in enumerate(h))
            assert h==c['total_lost_messages'] and Fraction(num,M*4**n)==Fraction(c['error'])
            if (M,n)==(6,17):
                if name=='A': a=num
                elif name=='B': bval=num
                else:raise AssertionError
            count+=1
            erased+=2**n
    assert (a,bval)==(11060999631,11052122598)
    print(json.dumps(dict(erasure_tables=count,patterns=erased,n17=[a,bval,6*4**17],five=five(),seven=seven()),indent=2))
if __name__=='__main__':main()
