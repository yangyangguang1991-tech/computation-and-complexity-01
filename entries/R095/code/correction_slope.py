from parity_weak import *
from math import factorial
from moment_kernel import subset,diff
def actual(N,d,k):
    prob=masses(N,d,k)
    a={j:v/C(2*N,j) for j,v in prob.items()}
    # normalize the coefficient polynomial on lower degrees to leading 1
    scale=a[k]
    if k>=2*(d-1):
        scale=diff([a[k-2*i] for i in range(1,d)])[-1]/(factorial(d-2)*2**(d-2))
    elif k>=2:scale=a[k-2]
    return {j:v/scale for j,v in a.items()}
def slope(N,d,k,deg=None):
    # compare V with mixed times V' above an arbitrary cutoff
    if deg==None:deg=d-1
    n=2*N;p=k-1;q=n-k
    v=diff(subset(N,k,actual(N,d,k)))
    w=diff(subset(N-1,p,actual(N-1,d-1,p)))+[F(0)]
    def scaled(a):return a*(n-a)*w[a-1]-(p-a)**2*w[a]
    return [(n-1)*v[a]/scaled(a) if scaled(a) else None for a in range(deg,k)]
if __name__=='__main__':
    for d in [3,4,5]:
        for r in range(6):
            k=10
            a=slope(k+r,d,k)
            print(d,r,[str(z) for z in a])
