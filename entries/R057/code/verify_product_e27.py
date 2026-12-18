"""Exact E27 rank-eight certificate. Run Python >=3.9 without -O.
The pauli Fano JSON file must be adjacent or in ../outputs/.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations,product
from math import comb, factorial, lcm
if not __debug__: raise RuntimeError("Assertions required")
beta=F(347,500)
R=2*beta

def fano():
  d=Path(__file__).resolve().parent
  path=d/'pauli_dual.json'
  if not path.is_file():path=d.parent/'outputs'/'pauli_dual.json'
  doc=json.loads(path.read_bytes())
  V=range(1,8)
  T=list(combinations(V,3))
  C=[({t for t in T if set(p)<=set(t)},1) for p in combinations(V,2)]
  C+=[({t for t in T if set(t)<=set(p)},1) for p in combinations(V,4)]
  C+=[({t for t in T if i in t and j not in t},2) for i,j in permutations(V,2)]
  C+=[({t for t in T if set(t).isdisjoint(p)},2) for p in [(6,7),(5,7)]]
  duals=doc['exact_duals']
  assert [tuple(row[:3]) for row in duals]==list(combinations_with_replacement(V,3))
  bad={}
  for a,b,c,target,rows in duals:
    coeff={i:F(s) for i,s in rows}
    assert len(coeff)==len(rows) and all(0<=i<100 and x>0 for i,x in coeff.items())
    n={t:sum(i<=a and j<=b and k<=c for i,j,k in permutations(t)) for t in T}
    assert sum(v for t,v in n.items() if t[0]^t[1]==t[2])==target
    assert sum(x*C[i][1] for i,x in coeff.items())==target
    for t in T: assert sum(x for i,x in coeff.items() if t in C[i][0])>=n[t]
    p,q=coeff.get(98,0),coeff.get(99,0)
    if p+q:bad[100*a+10*b+c]=(p,q)
  assert bad=={346:(1,1),355:(2,0),356:(1,0),445:(2,0),446:(2,2),455:(4,0),456:(2,0),555:(6,0),556:(6,0)}
  return dict(prefixes=len(duals),checks=len(duals)*len(T),uses={a:[int(x) for x in z] for a,z in bad.items()})

def kernel():
  assert sum(beta**i/factorial(i) for i in range(8))>2
  tail=(2*R)**19/factorial(19)/(1-2*R/20)
  assert tail<F(1,10**7)
  # Uniform mesh 1/4000 in x. Use integer common denominator for exp(2x) and psi(x).
  N=4000
  den=4*factorial(18)*N**18*lcm(*range(1,19))
  a=[F(2)**i/factorial(i) for i in range(19)]
  b=[F(1,4)]+[a[i+1]/4 if i%2 else a[i]/(2*i) for i in range(1,19)]
  assert all((v*den).denominator==1 for v in a+b)
  assert all((v*den/N**i).denominator==1 for z in (a,b) for i,v in enumerate(z))
  a,b=([int(t*den/N**i) for i,t in enumerate(z)] for z in (a,b))
  left=1
  right=1
  err=F(1,10**7)
  for x in range(-5552,5552):
    # positive coefficients, bound monomial by endpoints on same-sign interval
    lo=[min(x**i,(x+1)**i) for i in range(19)]
    hi=[max(x**i,(x+1)**i) for i in range(19)]
    def calc(z,v):
      return F(sum(t*v[i] for i,t in enumerate(z)),den)
    left=min(left,calc(b,lo)-err)
    right=min(right,(calc(a,lo)-err)/2-(F(x+1,N)+R)*(calc(b,hi)+err))
  assert left>0 and right>0
  return dict(intervals=11104,psi_lower_millionths=int(left*10**6),phi_minus_Rpsi_lower_millionths=int(right*10**6))

def remainder():
  W=(3,1,1,3)
  S=[(sum(1<<i for i in A),W[sum(i<3 for i in A)]) for A in combinations(range(8),4)]
  # cube vertex l_i in {0,beta}; integer numerator of 2s_A/beta
  v=max(sum(w*abs(2*bin(a&x).count('1')-bin(x).count('1'))**7 for a,w in S) for x in range(256))
  tail=F(v,6)*beta**7/(6*factorial(7))/(1-(4*beta)**2/72)
  assert tail<F(1,20)
  return dict(vertices=256,max_weighted_sum_times_six=v,tail=str(tail))

def spectral():
  deg=5
  L=lcm(*((beta**i*comb(r,i)/(comb(deg,i)*factorial(i))).denominator for i,r in product(range(6),repeat=2)))
  # product polynomial coeffs joined by subset cardinalities
  def partitions(n):
    result=[]
    for p in combinations_with_replacement(range(deg+1),n):
      a=[[1]+[0]*deg]+[[0]*(deg+1) for _ in range(n)]
      pmin=1
      pmax=0
      for j,r in enumerate(p):
        pf=[int(L*(beta**i)*comb(r,i)/(comb(deg,i)*factorial(i))) for i in range(deg+1)]
        neg=sum(x*(-1)**i for i,x in enumerate(pf))
        sinh=2*sum(pf[1::2])
        assert neg>0 and sinh>=0
        pmax=pmax*neg+pmin*sinh
        pmin*=neg
        pa=[[0]*(deg+1) for _ in range(n+1)]
        for h in range(j+1):
          for l,v in enumerate(a[h]):
            if v:
             for u,y in enumerate(pf[:deg-l+1]):
              pa[h][l+u]+=v*y*(-1)**u
              pa[h+1][l+u]+=v*y
        a=pa
      result.append((p,a,pmin,pmax))
    return result
  Y=partitions(5); mins=[]
  for I,x,w,z in partitions(3):
    for J,y,W,Z in Y:
      a=0
      for i in range(4):
        for j in range(1,deg+1,2):
          g=sum(x[i][l]*y[4-i][j-l] for l in range(j+1))
          a+=g*[3,-1,1,-3][i]*{1:2,3:-2,5:-1}[j]
      rhs=24*L**8+(42*w+56*z)*W
      mins.append((rhs-a,I,J,rhs,a))
  gap,i,j,_,_=min(mins)
  assert len(mins)==14112 and 5*gap>24*L**8
  return dict(cases=len(mins),scale=L,min_gap=str(F(gap,24*L**8)),min_index=[i,j])
if __name__=='__main__':
  print(json.dumps(dict(status="ok",fano=fano(),kernel=kernel(),tail=remainder(),bernstein=spectral()),indent=2))
