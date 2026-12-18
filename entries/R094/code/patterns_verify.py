"""Independent total-function enumeration with product matching and univariate integer tails."""
from itertools import combinations
from math import prod,gcd,lcm,comb
from fractions import Fraction as F
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from patterns_test import relation
def patterns(m):
    # split the signed subset into a positive and a negative half
    subsets={}
    for r in range(m):
        for L in combinations(range(1,m),r):
            a=prod(m+x for x in L)
            b=prod(m-x for x in L)
            g=gcd(a,b)
            subsets.setdefault((r,(a//g,b//g)),[]).append(L)
    for (r,key),plus in subsets.items():
        for center in (0,1):
            for right in plus:
                for left in subsets.get((m-1-r-center,key),[]):
                    yield (-m,)+tuple(-u for u in left[::-1])+(0,)*center+right+(m,)

def direct(m):
    # D times the basis polynomials in X=N-m-1, by direct cancellation
    def mul(lin):
        a=[1]
        for v in lin:
            a=[v*x+y for x,y in zip(a+[0],[0]+a)]
        return a
    rows=[mul(list(range(m+2,2*m+2))*2)]
    for h in range(1,m+1):
        factors=list(range(m+2,2*m+2))*2
        den=F(1)
        for i in range(h):
            factors.remove(m+i+2)
            factors.append(m+1-i)
            den*=F(m+i+1,m-i)
        a=[den*v for v in mul(factors)]
        b=[F(0)]*len(a)
        for i in range(1-h,h+1):
            f=factors[:]
            f.remove(m+1+i)
            for k,t in enumerate(mul(f)+[0]):
                b[k]+=a[k]/(m+i)-den*t
        rows.extend([a,b])
    L=lcm(*(x.denominator for row in rows for x in row))
    return [[int(x*L) for x in col] for col in zip(*rows)]

def evalpoly(p,x):
    v=0
    for u in p[::-1]:v=v*x+u
    return v

def tail(p):
    top=len(p)-1
    while not p[top]:top-=1
    assert top>=0 and p[top]
    if p[top]<0:p=[-x for x in p]
    a=0
    while not all(sum(comb(i,j)*p[i]*a**(i-j) for i in range(j,top+1))>=0 for j in range(top+1)):
        a=max(1,2*a)
    return a

def verify():
    ref=json.loads(Path(__file__).with_name('patterns_test.json').read_text(encoding='utf8'))
    report=[]
    for case in ref['records']:
        m=case['m']
        cols=direct(m)
        count=dict(asymmetric=0,odd=0,even=0)
        witnesses=[]
        checks=0
        maxstop=0
        for A in patterns(m):
            if A==tuple(range(-m,m+1,2)):continue
            key,weights=relation(m,A)
            count[key]+=1
            p=[sum(a*b for a,b in zip(weights,c)) for c in cols]
            assert any(p)
            stop=tail(p)
            maxstop=max(stop,maxstop)
            checks+=stop+1
            for i in range(stop+1):
                if evalpoly(p,i)==0:
                    assert all(x in A and -x in A for x in (m,m-1,m-2))
                    witnesses.append((m+1+i,A))
        assert sorted(witnesses)==sorted((d['N'],tuple(d['A'])) for d in case['candidates'])
        assert count==case['after_endpoint_excluding_alternating']
        report.append(dict(m=m,patterns_matching_endpoints=sum(count.values()),max_shift=maxstop,
                           integer_points_checked=checks,concavity_exclusions=len(witnesses)))
        print(report[-1],flush=True)
    return dict(passed=True,records=report)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    report=verify()
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
