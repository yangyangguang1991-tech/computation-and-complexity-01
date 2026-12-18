"""Exact end-to-end certificates for the pairing bounds, standard library, Python 3.10+.
The search program and floating point linear algebra are not used here."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache
import json,itertools,sys
if not __debug__:raise SystemExit('keep assertions enabled')
root=Path(__file__).resolve().parent
def dec(x,n=14):
    a=(x.numerator*10**n)//x.denominator
    return str(a//10**n)+'.'+str(a%10**n).rjust(n,'0')
def compare():
    # In the doublet with P=diag(1,0), X=F^(1/2) G^(-1) F^(1/2).
    r=Q('1.8823924');s=Q('0.4577693')
    a=r*(1+(1/s-1)/4);d=1+3*(1/s-1)/4
    tr=a+d;det=r/s
    pol=lambda z:z*z-tr*z+det
    lo=Q('2.91989546335');hi=Q('2.91989546336')
    assert tr/2<lo<hi and pol(lo)<0<pol(hi)
    vmin=tr-hi;vmax=tr-lo
    assert 0<vmin<vmax<a<lo
    wm=(a-vmin)/(lo-vmax)
    up=Q('1.53513622983');vp=Q('1.14677568885')
    assert 1>wm>0 and up>vp>0 and up**5>hi**2 and vp**5>vmax**2
    z=(wm*up+(1-wm)*vp)/r
    assert z<Q(3,4)
    c5=3**5*((3+r)/4)**3*((3+s)/4)**2
    assert Q('3.1897693273')**5<c5<Q('3.1897693274')**5
    return dict(single_site_inverse_upper_below=dec(z+Q(1,10**13)),base_lower='3.1897693273',base_upper='3.1897693274')
def tr(A):return list(map(list,zip(*A)))
def matmul(A,B):
    Bt=tr(B)
    return [[sum(x*y for x,y in zip(r,c)) for c in Bt] for r in A]
def add(A,B):return [[x+y for x,y in zip(r,s)] for r,s in zip(A,B)]
def margin(A):
    assert A==tr(A)
    return min(2*r[i]-sum(abs(x) for x in r) for i,r in enumerate(A))
def twirl(A):
    # Return n! times the permutation average on every ordered pair of words.
    d=len(A);n=d.bit_length()-1
    def key(i,j):return (i.bit_count(),j.bit_count(),(i&j).bit_count())
    totals={};counts={}
    for i,row in enumerate(A):
        for j,x in enumerate(row):
            b=key(i,j)
            totals[b]=totals.get(b,0)+x;counts[b]=counts.get(b,0)+1
    for b in totals:
        assert factorial(n)%counts[b]==0
        totals[b]*=factorial(n)//counts[b]
    return [[totals[key(i,j)] for j in range(d)] for i in range(d)]
def transfer(K,H):
    d=len(H);S=[[0]*d for _ in range(d)]
    for M in K:
        assert (M==tr(M) or M==[[-a for a in row] for row in tr(M)])
        S=add(S,matmul(matmul(M,H),tr(M)))
    return twirl(S)
def energy(c,K):
    """Sum of <K,2^n T(uu*)K> for unnormalized u indexed by Hamming weight.
    The local (row,column) pairs 00,01,10,11 label the two copies.
    A matrix element of 2T in the input variables is zero, x, y,
    3+xy, 1+3xy, 3+3xy, or -1-xy. Count local types with bit masks."""
    n=len(c)-1;d=1<<n;allbits=d-1
    @lru_cache(None)
    def coeff(b0,b3,other,left,right):
        v=[1]
        for a,b,j in [(3,1,b0),(1,3,b3),(1,1,other)]:
            for _ in range(j):v=[x*a+y*b for x,y in zip(v+[0],[0]+v)]
        assert left+right+len(v)==n+1
        return sum(x*c[left+i]*c[right+i] for i,x in enumerate(v))
    rows=[[],[]]
    for i in range(d):
        for j in range(d):
            V=[M[i][j] for M in K]
            if any(V):
                z=i^j
                # odd1: 01, odd2: 10
                rows[z.bit_count()%2].append((i,j,z,z&j,z&i,V))
    ans=0
    for arr in rows:
        for u,(i,j,z,o1,o2,V) in enumerate(arr):
            for v in range(u+1):
                a,b,t,p1,p2,U=arr[v]
                if z&t&(i^a):continue
                even=allbits^(z|t)
                diff=(even&(i^a)).bit_count()
                same=(z&t).bit_count()
                b3=(even&i&a).bit_count()
                b0=even.bit_count()-diff-b3
                # x means E_01, y means E_10. Mixed orientations at distinct sites.
                x=((o1&~t)|(p2&~z)).bit_count()
                y=((o2&~t)|(p1&~z)).bit_count()
                val=coeff(b0,b3,diff+same,x,y)
                if val:
                    dot=sum(l*r for l,r in zip(V,U))
                    ans+=dot*val*3**same*(-1)**diff*(1 if v==u else 2)
    return Q(ans,d*sum(comb(n,j)*x*x for j,x in enumerate(c)))
def witness(n):
    p=json.loads((root/f'pairing_w{n}.json').read_text(encoding='utf8'))
    c,K,H,r=p['c'],p['K'],p['H'],Q(p['base'])
    d=2**n;f=factorial(n)
    assert p['n']==n and len(c)==n+1 and any(c) and all(type(x)==int for x in c)
    assert not any(c[1::2])
    assert all(len(L)==d and all(len(row)==d and all(type(x)==int for x in row) for row in L) for L in K+[H])
    assert margin(H)>0 and twirl(H)==[[f*x for x in row] for row in H]
    W=transfer(K,H)
    E=energy(c,K)
    assert E>0
    # f*(Tr TW)H - r^n * f*Phi_W(H) > 0 implies a feasible dual value > r^n.
    factor=E*f/(r**n)
    A=[[factor.numerator*x-factor.denominator*y for x,y in zip(g,h)] for g,h in zip(H,W)]
    assert margin(A)>0
    return dict(n=n,amplitudes=c,terms=len(K),trace=str(E),H_margin=margin(H),
                scaled_slack_margin=margin(A),base_strict_lower=p['base'])
def main(ns):
    out=dict(all_states=compare(),witnesses=[witness(n) for n in ns])
    print(json.dumps(out,indent=2))
    if not sys.argv[1:]:
        (root/'pairing_exact.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main([int(x) for x in sys.argv[1:]] or [3,4,5,6])
