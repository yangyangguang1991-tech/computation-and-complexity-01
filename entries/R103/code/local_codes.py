"""Length-flexible stabilizer and binary covering constructions. Standard Python.
Four elements 0,1,w,w+1 are encoded by 0,1,2,3, with w^2=w+1.
Integers pack field vectors two bits at a time, low coordinate first.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import json,sys
mul=((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
bar=(0,1,3,2)
def digit(x,i):return (x>>(2*i))&3
def smul(a,x):
    y=0
    i=0
    while x:
        y|=mul[a][x&3]<<i
        x>>=2
        i+=2
    return y
def rem(z,f):
    n=(f.bit_length()-1)//2
    assert digit(f,n)==1
    while z>=4**n:
        t=(z.bit_length()-1)//2
        z^=smul(digit(z,t),f)<<(2*(t-n))
    return z
@lru_cache(None)
def irreducible(n):
    # Monic polynomial with no proper monic divisor of degree <= n/2.
    divisors=[4**j+a for j in range(1,n//2+1) for a in range(1,4**j) if a%4]
    for c in range(1,4**n):
        if c%4 and all(rem(4**n+c,f) for f in divisors):return 4**n+c
    raise ValueError('polynomial missing')
def times(a,b,f):
    x=0
    while a:
        x^=smul(a&3,b)
        a>>=2
        b<<=2
    return rem(x,f)

@lru_cache(None)
def points(a):
    # Projective points with top nonzero coefficient normalized to 1.
    return tuple(4**j+x for j in range(a) for x in range(4**j))
def dims(p):
    assert p>=66
    a=b=3
    while (4**b+4**(a+1)-2)//3<=p-24:a,b=b,a+1
    L=p-(4**a+4**b-2)//3
    g=next(y for y in range(5) if L>=7*y and (L-7*y)%5==0)
    f=(L-7*g)//5
    assert 24<=L<=4**a+23 and 0<=f and f+g<=4**b-1
    assert (3*p-70)**2<25*(4**(a+b))
    return a,b,f,g
def make(p):
    a,b,f,g=dims(p)
    s,t=4**a,4**b
    H=list(points(a))+[s*h for h in points(b)]
    seven=[u+4*v+16*w for u,v,w in product([0,1],repeat=3) if u+v+w]
    F=irreducible(b)
    for z in range(1,f+g+1):
        H.extend(x+s*times(z,x,F) for x in (points(2) if z<=f else seven))
    assert len(H)==p
    return H,(a,b,f,g)
def verify(H,shape):
    a,b,f,g=shape
    p=len(H)
    q=a+b
    assert all(0<h<4**q for h in H)
    # Every projective ray must be distinct and all axis rays are present.
    synd={0}|{smul(i,h) for h in H for i in (1,2,3)}
    assert len(synd)==1+3*p
    assert all(x in synd for x in range(4**a))
    assert all(y*4**a in synd for y in range(4**b))
    R=[[digit(h,i) for h in H] for i in range(q)]
    for row in R:
        for other in R:
            val=0
            for x,y in zip(row,other):val^=mul[x][bar[y]]
            assert val==0
    return dict(length=p,axes=[a,b],groups5=f,groups7=g,syndromes=4**q,logical_qubits=p-2*q)
def binary_columns(p):
    assert p>=6
    a=b=2
    while 2**b+2**(a+1)<=p+2:a,b=b,a+1
    s,t=2**a,2**b
    cols=list(range(1,s))+[s*y for y in range(1,t)]
    for y in range(1,t):
        if len(cols)==p:break
        for x in range(1,s):
            if len(cols)==p:break
            cols.append(x+s*y)
    assert len(cols)==p and len(set(cols))==p and (p+2)**2<9*s*t
    return a+b,cols
def run():
    tests=[]
    witnesses={}
    special=[66,67,68,69,70,80,129,130,131,193,194,195,256,385,386,513,1023]
    for p in sorted(set(range(66,201))|set(special)):
        H,params=make(p)
        tests.append(verify(H,params))
        if p in special:witnesses[str(p)]=dict(columns=H,rank4=sum(params[:2]))
    binary={}
    for p in range(6,161):
        k,L=binary_columns(p)
        assert {x^y for x in [0]+L for y in [0]+L}==set(range(2**k))
        if p in [6,9,10,15,16,22,31,63,127]:
            binary[str(p)]=dict(check_bits=k,columns=L)
    for p in range(66,100001):dims(p)
    return dict(passed=True,parameter_checks=99935,binary_checks=155,pauli_tests=tests,
                pauli_witnesses=witnesses,binary_witnesses=binary)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if len(sys.argv)==1:
        obj=run()
        print('Pauli codes',len(obj['pauli_tests']),'witnesses',len(obj['pauli_witnesses']))
        Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    else:
        p=int(sys.argv[1])
        if p<66:raise SystemExit('need p>=66')
        H,info=make(p)
        print(json.dumps(dict(**verify(H,info),columns=H),indent=1))
