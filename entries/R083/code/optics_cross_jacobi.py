"""Exact checks of the Jacobi evolution in the threshold proof.

Formal variable tau = i t / sqrt(gamma).  A real power series B(tau)
is conjugated on this axis by replacing tau by -tau. All checks use
rational arithmetic and compare coefficients, not sampled floating values.
"""
from fractions import Fraction as F
from math import factorial, comb
from collections import Counter
import json

D = 16
stats = Counter()

def mul(p, q, m):
    return sum((p[j]*q[m-j] for j in range(m+1)), F(0))

def verify(gamma, L):
    # L = 2 cosh(u). Variables A and z solve their scalar equations.
    z, A = [F(0)], [F(1)]
    for m in range(D):
        z.append((L*z[m] - (m==0) - mul(z,z,m))/(m+1))
        A.append(-gamma*mul(z,A,m)/(m+1))
    # Direct verification of the closed formula for z by multiplying
    # through by cosh(tau*sinh u) - coth(u) sinh(tau*sinh u).
    h2 = (L*L-4)/4
    den = [h2**(m//2)*(-L/2 if m%2 else 1)/factorial(m) for m in range(D+1)]
    for m in range(D+1):
        assert mul(z,den,m)==(-h2**(m//2)/factorial(m) if m%2 else 0)
        stats['riccati_closed_form'] += 1
    # Independently apply the tridiagonal matrix repeatedly.
    state=[F(1)]+[F(0)]*(D+1)
    B=[[F(0)]*(D+1) for _ in range(D+1)]
    for m in range(D+1):
        for j in range(D+1):
            B[j][m]=state[j]
        state=[(L*j*state[j]-j*state[j-1]-(gamma+j)*state[j+1])/(m+1)
               for j in range(D+1)]+[F(0)]
    ans=A
    for j in range(D+1):
        assert B[j]==ans
        stats['evolution_coefficients'] += D+1
        ans=[mul(ans,z,m) for m in range(D+1)]
    mean=[-2*gamma*(L*L-4)**(m//2-1)/factorial(m) if m>=2 and m%2==0
          else F(0) for m in range(D+1)]
    weights=[F(comb(gamma-1+j,j)) for j in range(D+1)]
    for m in range(D+1):
        prob=[w*sum(((-1)**(m-a)*b[a]*b[m-a] for a in range(m+1)),F(0))
              for w,b in zip(weights,B)]
        assert sum(prob)==(m==0)
        assert sum(j*p for j,p in enumerate(prob))==mean[m]
        assert sum(j*j*p for j,p in enumerate(prob))==mean[m]+(1+F(1,gamma))*mul(mean,mean,m)
        stats['probability_moment_coefficients'] += 3

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Please run without -O.')
    for gamma in (2,3,4,8,17,100,1001):
        for L in (F(2),F(200001,100000),F(5,2),F(7,2),F(13),F(101)):
            verify(gamma,L)
            stats['parameter_pairs'] += 1
    print(json.dumps(dict(status='pass',degree=D,counts=stats),indent=2,sort_keys=True))
