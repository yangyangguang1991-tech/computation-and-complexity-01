"""Test conditional negativity on the (k-1)-slice."""
from fractions import Fraction as F
from math import comb
def C(v,a):
    return comb(v,a) if 0<=a<=v else 0
def kernel(N,k,mode):
    n=2*N
    p=k-1
    q=n-1-p
    ret=[F(0)]*(p+1)
    for a in range(k%2,k,2):
        for b in range(k%2 if mode!='cross' else k,k+1,2):
            for i in range(min(a,b)+1):
                h=(a+b)//2-i
                ret[h]+=C(n,a)*C(a,i)*C(n-a,b-i)
    tab=[F(y,C(p,h)*C(q,h)) for h,y in enumerate(ret)]
    row=tab[::-1];dc=[]
    while row:
        dc.append(row[0])
        row=[y-x for x,y in zip(row,row[1:])]
    return tab,dc
if __name__=='__main__':
    for mode in ['cross','sq']:
        for N in [4,6,10]:
            for k in [N,N-1,N-2]:
                v,d=kernel(N,k,mode)
                print(N,k,mode,' '.join(str(x) for x in d))
