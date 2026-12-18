"""Audit using only the exported columns. No field extension arithmetic.
Independently check binary commutation, rank and all pairs of syndromes.
"""
from pathlib import Path
from itertools import combinations
from math import isqrt
import json

def rank(basis):
    R={}
    for v in basis:
        while v:
            j=v.bit_length()
            if j not in R:
                R[j]=v
                break
            v^=R[j]
    return len(R)
def check(rows,p,all_paulis=True):
    for (x,z),(u,v) in combinations(rows,2):
        assert ((x&v)^(z&u)).bit_count()%2==0
    r=len(rows)
    assert rank([x+(z<<p) for x,z in rows])==r
    assert all((x|z)<1<<p for x,z in rows)
    synd=[0]
    for j in range(p):
        a=sum(((z>>j)&1)<<i for i,(x,z) in enumerate(rows))
        b=sum(((x>>j)&1)<<i for i,(x,z) in enumerate(rows))
        synd.extend([a,b,a^b] if all_paulis else [a])
    assert len(set(synd))==len(synd)
    covered=bytearray(1<<r)
    for x in synd:
        for y in synd:covered[x^y]=1
    assert 0 not in covered
    return dict(p=p,generators=r,singles_incl_I=len(synd),covered=sum(covered),logical_qubits=p-r)
def certify_pauli(C,r):
    R=[]
    for i in range(r):
        x=sum(((c>>(2*i))&1)<<j for j,c in enumerate(C))
        z=sum(((c>>(2*i+1))&1)<<j for j,c in enumerate(C))
        # Multiplication by w sends (x,z) to (z,x+z).
        R.extend([(x,z),(z,x^z)])
    return check(R,len(C))
def certify_x(C,r):
    return check([(0,sum(((c>>i)&1)<<j for j,c in enumerate(C))) for i in range(r)],len(C),False)
def css(t):
    p=(1<<t)-1
    checks=[sum((((j+1)>>i)&1)<<j for j in range(p)) for i in range(t)]
    return check([(z,0) for z in checks]+[(0,z) for z in checks],p)
def bound(p):
    n=p+1
    R=(1<<p)*n*(n-1)
    den=15*n*n-63*n+68
    c=(isqrt(12*R*R)-3*R)//den+1
    assert (den*(c-1)+3*R)**2 < 12*R*R < (den*c+3*R)**2
    lower=[]
    for v in (1,3):
        d=1+v*p+v*v*p*(p-1)//2
        z=c-(d-2)//2
        lower.append(max(1,(z+d-1)//d))
    return dict(p=p,negative_count=c,X_lower=lower[0],Pauli_lower=lower[1])
def run():
    d=json.loads(Path(__file__).with_name('local_codes.json').read_text(encoding='utf8'))
    tests=[]
    binary=[]
    for p,w in sorted(d['pauli_witnesses'].items(),key=lambda x:int(x[0])):
        obj=certify_pauli(w['columns'],w['rank4'])
        assert obj['p']==int(p)
        tests.append(obj)
    for p,w in d['binary_witnesses'].items():
        obj=certify_x(w['columns'],w['check_bits'])
        assert obj['p']==int(p)
        binary.append(obj)
    css_tests=[css(t) for t in range(3,9)]
    examples=[bound(p) for p in [15,31,63,66,80,127]]
    return dict(passed=True,pauli=tests,binary=binary,css=css_tests,bounds=examples)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=run()
    print(obj['bounds'])
    print(obj['pauli'][-1])
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
