from correction_check import *
def diag(N,d,k):
    n=2*N
    c=validate_profile(N,d,k)
    co=[ci*ci/C(n-i,i) for i,ci in enumerate(c)]
    residual=[(v*F(2**k,factorial(k)))**2 for v in value(N,d,k)]
    out=[]
    for i in range(d):
        M=N-i
        j=k-i
        if i<len(co):
            u=theta2(M,j)
            for t in range(M+1):
                T=sum(K(M,h,t) for h in range(j%2,j,2))+u*K(M,j,t)
                residual[t]-=co[i]*T*T
        v=residual[M]/C(2*M,j)**2
        out.append(v)
        residual=[(residual[t]-v*K(M,j,t)**2)/(4*(M*M-t*t)) for t in range(M)]
    return out
if __name__=='__main__':
    for d in range(2,10):
        for r in [0,3,8,15]:
            k=10
            q=diag(k+r,d,k)
            print(d,r,['%.3g'%x for x in q])
