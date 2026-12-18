"""Finite exclusion via subset ratios and direct modular Hermite interpolation.
Independent of all earlier code. A certified nonzero residue excludes equality."""
from math import prod,gcd
from functools import lru_cache
from pathlib import Path
from itertools import combinations
import json

MOD=1000000007
@lru_cache(None)
def inv(y):
    # Directly verify every inverse used. Primality is unnecessary.
    z=pow(y,-1,MOD)
    assert (z*y)%MOD==1
    return z
def patterns(m):
    table={}
    for k in range(m):
        for sub in combinations(range(1,m),k):
            u=prod(m+a for a in sub)
            v=prod(m-a for a in sub)
            g=gcd(u,v)
            table.setdefault((k,u//g,v//g),[]).append(sub)
    for (k,u,v),seq in table.items():
        for zero in (0,1):
            for left in seq:
                for right in table.get((m-1-k-zero,u,v),[]):
                    yield (-m,)+tuple(-a for a in reversed(left))+(0,)*zero+right+(m,)
def data(m,N):
    y={}
    for a in range(-m,m+1):
        f=1
        for z in range(abs(a)):
            f=f*(N-z)*(m+1+z)*inv(m-z)*inv(N+1+z)%MOD
        df=f*sum(inv(m+i)-inv(N+i) for i in range(1-abs(a),1+abs(a)))%MOD
        y[a]=(f,df if a>=0 else -df)
    return y
def residual(A,m,values,sym):
    nodes=[a for a in A for i in range(2)]
    v=[values[a][0] for a in nodes]
    co=[v[0]]
    for j in range(1,len(nodes)):
        v=[((v[i+1]-v[i])*inv(nodes[i+j]-nodes[i]) if nodes[i+j]!=nodes[i]
             else values[nodes[i]][1])%MOD for i in range(len(v)-1)]
        co.append(v[0])
    if not sym:return co[-1]
    assert co[-1]==0
    def H(t):
        z=co[-1]
        for c,a in zip(reversed(co[:-1]),reversed(nodes[:-1])):
            z=(z*(t-a)+c)%MOD
        return z
    fail=next(h for h in range(m+1) if (m-h in A)!=(h%2==0))
    positive=m-fail in A
    opposite=[z for z in range(-m,m+1) if (z in A)!=positive]
    def column(j,t):
        return (prod((m-i)**2-t**2 for i in range(j))*prod((t-c)**2 for c in opposite if abs(c)<=m-j))%MOD
    wt={}
    for j in range(fail+1):
        t=m-j
        if (t in A)!=positive:continue
        value=values[t][0] if positive else H(t)
        diff=(value-sum(w*column(h,t) for h,w in wt.items()))%MOD
        if j==fail:return diff
        wt[j]=diff*inv(column(j,t))%MOD
    raise AssertionError
def test(m):
    d={N:data(m,N) for N in range(m+1,17)}
    count=exc=asym=sym=0
    cases=[]
    for A in patterns(m):
        if A==tuple(range(-m,m+1,2)):continue
        count+=1
        if A[:3]==(-m,1-m,2-m) and A[-3:]==(m-2,m-1,m):
            exc+=1
            continue
        reflects=all(x==-y for x,y in zip(A,reversed(A)))
        if reflects:sym+=1
        else:asym+=1
        for N,values in d.items():
            if not residual(A,m,values,reflects):cases.append(dict(N=N,A=A))
    print(m,count,exc,asym,sym,len(cases),flush=True)
    return dict(m=m,N=list(d),matched=count,concavity=exc,asym=asym,sym=sym,remaining=cases)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    rows=[test(m) for m in [13,14,15]]
    result=dict(passed=not any(row['remaining'] for row in rows),records=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
