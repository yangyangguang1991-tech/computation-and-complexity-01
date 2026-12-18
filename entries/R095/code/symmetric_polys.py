"""Exact polynomial arithmetic for the directions of the alternating family.
Ascending order of coefficients, little-endian. X=r=N-k.
"""
from math import gcd,lcm,comb,prod,factorial
from functools import lru_cache
from fractions import Fraction as F
import sys
from pathlib import Path

def trim(a):
    while a and not a[-1]:a.pop()
    return a

def add(a,b):
    n=min(len(a),len(b))
    return trim([a[i]+b[i] for i in range(n)]+(a[n:] if n<len(a) else b[n:]))
def scale(a,v):return [x*v for x in a] if v else []
def sub(a,b):return add(a,scale(b,-1))
def mul(a,b):
    if not a or not b:return []
    if len(a)>len(b): a,b=b,a
    if len(a)==1:return scale(b,a[0])
    if len(a)*len(b)>1024:
        # Kronecker substitution with signed (balanced) digits
        shift=(max(x.bit_length() for x in a)+max(x.bit_length() for x in b)
               +len(a).bit_length()+2+7)//8
        unit=1<<(8*shift)
        def pack(v):
            u=bytearray(len(v)*shift)
            c=0
            for i,x in enumerate(v):
                c,d=divmod(x+c,unit)
                u[i*shift:(i+1)*shift]=d.to_bytes(shift,'little')
            return int.from_bytes(u,'little')+(c<<(8*len(u)))
        n=len(a)+len(b)-1
        z=(pack(a)*pack(b)).to_bytes(n*shift,'little',signed=True)
        v=[]
        carry=0
        for i in range(n):
            y=int.from_bytes(z[i*shift:(i+1)*shift],'little',signed=True)
            v.append(y+carry)
            carry=int(y<0)
        return trim(v)
    u=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                u[i+j]+=x*y
    return trim(u)
def product(a):
    p=[1]
    for v in a:p=mul(p,v)
    return p
def at(a,x):
    v=0
    for u in reversed(a):v=v*x+u
    return v
def shift(a,x):
    b=[]
    for v in a[::-1]:b=add(mul(b,[x,1]),[v])
    return trim(b)
def divexact(a,b):
    assert b
    if not a:return []
    aa=a.copy()
    c=[0]*(len(a)-len(b)+1)
    for j in range(len(c)-1,-1,-1):
        c[j],rem=divmod(aa[j+len(b)-1],b[-1])
        assert not rem
        for i,x in enumerate(b):aa[i+j]-=c[j]*x
    assert not any(aa)
    return trim(c)
def primitive(a):
    if not a:return []
    g=gcd(*a)
    if a[-1]<0:g=-g
    return [x//g for x in a]
def pgcd(a,b):
    a,b=primitive(a),primitive(b)
    while b:
        while a and len(a)>=len(b):
            g=gcd(a[-1],b[-1])
            d=len(a)-len(b)
            a=primitive(sub(scale(a,b[-1]//g),[0]*d+scale(b,a[-1]//g)))
        a,b=b,a
    return a
def cancel(tab):
    nonzero=[p for p in tab if p]
    g=nonzero[-1]
    for p in nonzero[:-1]:
        g=pgcd(g,p)
        if len(g)==1:break
    g=primitive(g)
    ct=gcd(*(v for p in nonzero for v in p))
    if nonzero[-1][-1]<0:ct=-ct
    return [divexact(p,scale(g,ct)) for p in tab]
def central(j):
    return product([[j-1-2*i,1] for i in range(j)])
def initial(m):
    # interpolation on -m,-m+2,...,m; clear R*(R-1)*...*(R-m+1)
    # and the node denominator. Positive scalar normalization is harmless.
    c=central(m)
    q=central(m+1)
    nodes=list(range(-m,m+1,2))
    v=[]
    for a in nodes:
        h=abs(a)
        weight=F(at(c,a),prod(a-b for b in nodes if a!=b))
        weight*=prod((F(m-i,m+i+1) for i in range(h)),start=F(1))
        assert weight>0
        p=product([[m+i+1,1] for i in range(h)]+[[m-i,1] for i in range(h,m)])
        v.append((weight,divexact(q,[-a,1]),p))
    L=lcm(*(w.denominator for w,_,_ in v))
    return cancel([trim([sum(int(w*L)*t[i]*p[d] for w,t,p in v) for d in range(m+1)])
                    for i in range(m+1)])
def directions(m,verbose=False):
    tab=[None]*(m+2)
    tab[m+1]=[trim([c]) for c in central(m+1)]
    tab[m]=initial(m)
    for j in range(m-1,-1,-1):
        p,q=tab[j+1],tab[j+2]
        raw=[]
        for i in range(j+1):
            a=p[i-1] if i else []
            raw.append(shift(sub(mul(a,q[-1]),mul(p[-1],q[i])),-1))
        tab[j]=cancel(raw)
    for j,p in enumerate(tab):
        assert p[-1] and len(p)==j+1
        assert [at(a,0) for a in p]==scale(central(j),at(p[-1],0)),j
        assert at(p[-1],0)>0
        assert all(not a for i,a in enumerate(p) if (i+j)%2)
    if verbose:print('m',m,'degrees',[len(p[-1])-1 for p in tab], 'max deg',[max(len(t)-1 for t in p) for p in tab], 'den sign',min(min(p[-1]) for p in tab),flush=True)
    return tab
if __name__=='__main__':
    import json
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 12
    output=[directions(m,True) for m in range(1,limit+1)]
    Path(__file__).with_name('symmetric_directions.json').write_text(json.dumps(output,separators=(',',':'))+'\n',encoding='utf8')
