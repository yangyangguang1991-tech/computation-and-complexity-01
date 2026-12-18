"""Exact finite elimination for T=4, |A|=4 and a certificate for the 8-bit construction."""
from fractions import Fraction as F
from itertools import combinations
from math import prod,lcm
from pathlib import Path
import json

def deriv_ok(x,opposite,den):
    ds=[(x-y)*den[y] for y in opposite]
    L=lcm(*ds)
    return sum(L//v for v in ds)==0

def evaluate(x,A,den):
    fac=prod(x-w for w in den)
    return int(x in A) if not fac else sum(F(fac,(x-a)*den[a]) for a in A)

def eliminate():
    counts=dict(end_equal=0,quartic_bound=0,after_rejection_test=0,extra_zeros=0)
    after_derivative=[]
    passed=[]
    for n in range(8,113):
        for a in range(1,4):
            for b,c in combinations(range(a+1,n-1),2):
                p=a*b*c
                q=(n-a)*(n-b)*(n-c)
                d,rem=divmod(n*q,p+q)
                if rem or not c<d<n or a>n-d: continue
                A=(a,b,c,d)
                assert prod(n-i for i in A)==p*d
                counts['end_equal']+=1
                vals=[abs((x-a)*(x-b)*(x-c)*(x-d)) for x in range(n+1)]
                if max(vals)>p*d: continue
                counts['quartic_bound']+=1
                if all(sum(min(i,n-i)<j for i in A)<j for j in range(2,5)):
                    if vals.count(p*d)!=5: continue
                counts['after_rejection_test']+=1
                for C in combinations([i for i in range(a+1,d) if i!=b and i!=c],3):
                    counts['extra_zeros']+=1
                    D=(0,)+C+(n,)
                    nodes=A+D
                    den={i:prod(i-j for j in nodes if i!=j) for i in nodes}
                    if any(not deriv_ok(x,D if x in A else A,den)
                           for x in nodes if 3<x<n-3): continue
                    witness=None
                    for x in list(range(n+1))+[F(i,4) for i in range(12,4*(n-3)+1)]:
                        value=evaluate(x,A,den)
                        if not 0<=value<=1:
                            witness=[str(x),str(value)]
                            break
                    after_derivative.append(dict(n=n,A=A,C=C,violation=witness))
                    if witness is None: passed.append((n,A,C))
    assert passed==[(8,(1,3,5,7),(2,4,6))]
    return dict(counts=counts,after_derivative=after_derivative,passed=passed)

def W(l,t):
    return prod((4-i)**2-t*t for i in range(l))

def split(alpha):
    e=[]
    last=0
    for a in alpha:
        last=a-last
        assert last>=0
        e.append(last)
    assert last==0
    return e[:-1]

def certificate():
    g0=F(1,192**2)
    g1=(1-9**2*5**2*g0)/(7*9*25)
    g3=(1-9*g0-15*9*g1)/W(3,1)
    g2=F(1,9*W(2,2))
    g4=(1-W(2,0)*g2)/W(4,0)
    g=[g0,g1,g2,g3,g4]
    assert min(g)>0
    for t in range(-4,5):
        pol=[t*t*(t*t-4),t*(t*t-4),t*t-1,t,1]
        mass=[W(l,t)*g[l]*p*p for l,p in enumerate(pol)]
        assert sum(mass)==1 and min(mass)>=0
        assert mass[2]+mass[4]==int(t in (-2,0,2))
    e=split(g)
    a=[F(0)]*4
    b=[-4,-4,-1,0,0]
    for l,f in enumerate(e):
        R=4-l
        v=b[l]-b[l+1]
        a[l]+=f*(R*R+v)**2/(R*R)
        if l<3:a[l+1]+=f*v*v/(R*R)
        else:assert v==0
    return {k:list(map(str,v)) for k,v in dict(g=g,e=e,alpha3=a,edge3=split(a)).items()}

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    result=dict(passed=True,classification=eliminate(),eight_bit=certificate())
    s=json.dumps(result,indent=2)+'\n'
    Path(__file__).with_suffix('.json').write_text(s,encoding='utf8')
    print(s,end='')
