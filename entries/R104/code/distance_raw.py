"""Distance-five raw checks, with optional padding. Python 3.10+, standard library."""
import json,sys
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from math import comb
ROOT=Path(__file__).resolve().parent
LINES=((1,2,3),(4,8,12),(5,10,15),(6,11,13),(7,9,14))
def rem(x,f):
    while x.bit_length()>=f.bit_length():x^=f<<(x.bit_length()-f.bit_length())
    return x
@lru_cache(None)
def modpoly(m):
    for f in range(2**m+1,2**(m+1),2):
        if all(rem(f,d) for d in range(3,2**(m//2+1),2)):return f
    raise ArithmeticError
def times(a,b,f):
    r=0
    while b:
        if b&1:r^=a
        b>>=1;a<<=1
    return rem(r,f)
def cube(a,f):return times(a,times(a,a,f),f)
def tags(full):
    # Five two-bit simplex columns modulo simultaneous translation, or binary BCH.
    if full:return [(1<<(2*i),2<<(2*i)) for i in range(4)]+[(85,170)]
    return [(i+(cube(i,19)<<4),0) for i in range(1,15)]
def core(m,full):
    assert m%2==0 and m>=(6 if full else 4)
    f=modpoly(m)
    q=2**m
    def col(a,x,turn):
        if a==0:return 0
        u,v=x,cube(x,f)
        if turn:u,v=v,u
        b=times(a,a,f)
        return sum(times(i,j,f)<<(m*k) for k,(i,j) in enumerate(((a,u),(b,u),(a,v),(b,v))))
    pairs=[(i,j,t==4) for t,(i,j,k) in enumerate(LINES)] if full else [
        (i,0,t==4) for t,L in enumerate(LINES) for i in (L if t<4 else L[:2])]
    G=[]
    for (i,j,turn),(a,b) in zip(pairs,tags(full),strict=True):
        G.extend([(col(i,x,turn)+(a<<(4*m)),col(j,x,turn)+(b<<(4*m))) for x in range(q)])
    return G
def tail(n,full):
    if n==0:return []
    if not full:
        assert n>=5
        return [(1<<i,0) for i in range(4)]+[(15,0)]+[(1<<(i-1),0) for i in range(5,n)]
    assert n>=25
    return [(sum(1<<((i+t)%n) for t in (-3,-2,2,3)),1<<i) for i in range(n)]
def make(p,full):
    b,d,m=(5,25,6) if full else (14,5,4)
    assert p>=b*2**m+d
    while b*2**(m+2)+d<=p:m+=2
    n=p-b*2**m
    return m,core(m,full)+[(x<<(4*m+8),z<<(4*m+8)) for x,z in tail(n,full)]
def singles(G,full):
    return [[x,z,x^z] if full else [x] for x,z in G]
def rank(vs):
    rows={}
    for v in vs:
        while v:
            j=v.bit_length()
            if j in rows:v^=rows[j]
            else:rows[j]=v;break
    return len(rows)
def commute(G):
    # For a syndrome pair (a,b) on a site, the row labels are (b_i,a_i).
    comm=[0]*max(max(x,z).bit_length() for x,z in G)
    for x,z in G:
        for w,r in [(x,z),(z,x)]:
            while w:
                k=w&-w;comm[k.bit_length()-1]^=r;w-=k
    assert not any(comm)
def check(G,full):
    commute(G)
    L=singles(G,full)
    seen={0}
    for i,T in enumerate(L):
        seen.update(T)
        for j in range(i):
            seen.update(x^y for x in T for y in L[j])
    p=len(G)
    r=rank(c for pair in G for c in pair)
    assert len(seen)==sum(comb(p,j)*(3 if full else 1)**j for j in range(3))
    return dict(p=p,full=full,rank=r,distinct_weight_le_2=len(seen))
def groups(G,m,full):
    q=1<<m
    result=[]
    L=singles(G,full)
    for offset in range(0,len(G),q):
        for C in zip(*L[offset:offset+q]):
            assert len({v>>(4*m) for v in C})==1
            result.append(C)
    return result
def run():
    records=[]
    for full,m in [(False,4),(True,6)]:
        G=core(m,full)
        C=groups(G,m,full)
        t=check(G,full)
        assert t['rank']==4*m+8
        records.append(dict(**t,modulus=modpoly(m),m=m,groups=C))
    checks=[]
    for full,p in [(False,229),(False,254),(False,900),(False,901),(True,345),(True,376),(True,1304),(True,1305)]:
        m,G=make(p,full)
        checks.append(dict(m=m,**check(G,full)))
    for r in range(25,105):
        assert sum(3**j*comb(r,j) for j in range(5))<2**r
        check(tail(r,True),True)
    return dict(passed=True,cores=records,padded=checks,tail_tests=80)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if len(sys.argv)>1:
        assert sys.argv[1] in ['X','P']
        m,G=make(int(sys.argv[2]),sys.argv[1]=='P')
        print(json.dumps(dict(m=m,columns=G)))
    else:
        data=run()
        Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
        print([{k:v for k,v in r.items() if k!='groups'} for r in data['cores']])
        print(data['padded'])
