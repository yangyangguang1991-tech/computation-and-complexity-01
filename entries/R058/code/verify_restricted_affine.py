"""Gaussian-integer spot checks for the E27 affine transposition and mixed moments.
This is a finite audit on a noncommuting complex example, not a substitute
for the dimension-free proof. Python 3.10+, standard library only.
"""
from itertools import product
from functools import lru_cache
import json
assert __debug__
I=range(4)
def times(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c
def plus(z,w):
    return z[0]+w[0],z[1]+w[1]
def total(it):
    a=b=0
    for x,y in it:
        a+=x
        b+=y
    return a,b
def multiply(it):
    z=(1,0)
    for x in it:
        z=times(z,x)
    return z
def bar(z):
    return z[0],-z[1]
def norm(z):
    return z[0]**2+z[1]**2
def mat(f):
    return tuple(tuple(f(i,j) for j in I) for i in I)
def tr(A):
    return total(A[i][i] for i in I)
def transpose(A):
    return mat(lambda i,j:A[j][i])
def mm(A,B):
    return mat(lambda i,j:total(times(A[i][h],B[h][j]) for h in I))
def scale(A,t):
    return mat(lambda i,j:times(A[i][j],(t,0)))
def adj(A):
    return mat(lambda i,j:bar(A[j][i]))

# Each unnormalized Householder has H H^* = 49 I.
units=[(1,0),(0,1),(-1,0),(0,-1)]
def projection(k,r):
    u=tuple(times(units[(i*i+k*i+((9*k+i*i+2*i*k)//3))%4],
                  (1+(i==k%4),0)) for i in I)
    assert sum(map(norm,u))==7
    H=mat(lambda i,j:plus((7*(i==j),0),times((-2,0),times(u[i],bar(u[j])))))
    A=mat(lambda i,j:total(times(H[i][s],bar(H[j][s])) for s in range(r)))
    assert adj(A)==A and mm(A,A)==scale(A,49) and tr(A)==(49*r,0)
    return A
rs=(1,1,2,3,2,3,3,1)
E=[projection(i,r) for i,r in enumerate(rs)]
E.extend([transpose(A) for A in E])
def pauli(x,z):
    return mat(lambda i,j:
        units[((x&z).bit_count()+2*(j&z).bit_count())%4] if i==j^x else (0,0))
P=[pauli(x,z) for x,z in product(I,repeat=2)]
assert all(A==adj(A) for A in P)
assert all(tr(mm(A,B))==(4*(A==B),0) for A,B in product(P,repeat=2))
PE=[[mm(A,B) for A in P] for B in E]
@lru_cache(None)
def table(i,j):
    return tuple(total(times(A[s][t],B[t][s]) for s,t in product(I,repeat=2))
                 for A,B in product(PE[i],PE[j]))
def quantum(pi,fix):
    p=[(k+8 if fix and (i^k)&4 else k) for i,k in enumerate(pi)]
    return total(multiply(v) for v in zip(*(table(p[i],p[i+4]) for i in I)))
def affine():
    for t,a,b,c in product(range(8),repeat=4):
        p=tuple(t ^ (a if i&1 else 0) ^ (b if i&2 else 0) ^ (c if i&4 else 0)
                for i in range(8))
        if len(set(p))==8:
            yield p
def main():
    Q=quantum(range(8),True)
    assert Q[0]>0 and Q[1]==0
    cubes=[(x,x^u,x^v,x^u^v,w,w^u,w^v,w^u^v) for x,u,v,w in product(I,repeat=4)]
    b=[E[i+(8 if i>=4 else 0)] for i in range(8)]
    expanded=total(multiply(b[i][l[i]][m[i]] for i in range(8))
                   for l,m in product(cubes,repeat=2))
    assert times((16,0),expanded)==Q
    nm=0
    for i,j in product(range(16),repeat=2):
        vals=[norm(z) for z in table(i,j)]
        xi=[x for x,y in table(i,i)]
        xj=[x for x,y in table(j,j)]
        assert all(y==0 for x,y in table(i,i))
        assert sum(vals)==16*49**4*rs[i%8]*rs[j%8]
        assert sum(x*x for x in vals)==sum(a*a*b*b for a,b in zip(xi,xj))
        nm+=1
    checks=negative=0
    for pi in affine():
        assert quantum(pi,True)==Q
        checks+=1
        negative+=quantum(pi,False)!=Q
    assert checks==1344 and negative==1152
    print(json.dumps(dict(status='ok',scaled_trace=Q[0],cube_value=expanded[0],
                          matrix_dimension=4,projector_scale=49,
                          mixed_pairs=nm,affine_permutations=checks,
                          mismatches_omitting_transpose=negative),indent=2))
if __name__=='__main__':
    main()
