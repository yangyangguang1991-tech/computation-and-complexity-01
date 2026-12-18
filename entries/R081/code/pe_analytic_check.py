"""Exact rational audit for the LOCC gap note, analytic. Python 3 standard library.
Directions are numerator vectors with their own Euclidean normalization.
All displayed decimal thresholds below are rationals. No external data.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def cross(x,y):
    a,b,c=x
    d,e,f=y
    return b*f-c*e,c*d-a*f,a*e-b*d
def neg(x):
    return tuple(-u for u in x)
def sq(x):
    return dot(x,x)

v={1:(-2,2,-1),2:(0,0,1),3:(12,4,3),4:(3,-6,2)}
d={1:3,2:1,3:13,4:7}
p={1:126,2:1,3:39,4:112}
w=(-87,50,277)
assert sq(w)<300**2
for i in v:
    assert sq(v[i])==d[i]**2
    assert dot(w,v[i])==(277 if i==2 else -1)*d[i]
assert all(sum(Q(p[i]*v[i][k],d[i]) for i in v)==0 for k in range(3))
points=[]
for i,j in combinations(v,2):
    a=cross(v[i],v[j])
    assert 100*sq(a)>9*d[i]**2*d[j]**2
    for l in (i,j):
        x,y=a,cross(a,v[l])
        for t in range(4):
            points.append((10*i+j,t,l,x,y))
            x,y=y,neg(x)
assert len(points)==48
R=Q(3,1000)
m=Q(1,1250)
# angular arc / chord margins and the integral estimate
r=R-m/4
assert 9*r*r*(1-r*r/4)>100*m*m
assert Q(8,4096)<Q(1,20)**2
assert (Q(1,4)-Q(1,32))**2>Q(1,25)
assert Q(1,2)<(1-Q(29,100))**2 and Q(29,100)**2>Q(1,12)
cost=48*125*Q(22,7)/m**4 + 4096/m**2
assert cost<5*10**16
# code, exposing numerator, L^2, norm cap, f and g margins, cuts, positive payoff
rows=[
    (23,(6,2,-5),Q(40),'1.28','.010','.010','.008','.005','.000009'),
    (24,(0,-3,-2),Q(36,5),'1.35','.017','.033','.012','.016','.000140'),
    (12,(5,-2,7),Q(49,2),'1.79','.0034','.0134','.0025','.0065','.0000028')]
factor=1
for k,h,L2,*values in rows:
    H,F,G,s,t,c=map(Q,values)
    a=cross(v[k//10],v[k%10])
    assert sq(h)<H*H*L2 and H< Q(9,5)
    hits=0
    for pair,turn,label,x,y in points:
        if pair==k and turn==0:
            assert dot(a,x)>0 and dot(a,x)**2==sq(a)*sq(x)
            assert dot(h,y)>0 and dot(h,y)**2==L2*sq(y)
            hits+=1
        else:
            assert dot(a,x)<=0 or dot(a,x)**2<=(1-F)**2*sq(a)*sq(x)
            assert dot(h,y)<=0 or dot(h,y)**2<=(1-G)**2*L2*sq(y)
    assert hits==2
    # A unit vector close to another unit vector. Use reverse triangle inequality.
    assert F>s and (2*F+R**2-2*s)>0 and (2*F+R**2-2*s)**2>8*F*R**2
    assert G-H*R>t
    assert s>R**2/2 and t>H*R and (s-R**2/2)*(t-H*R)>c
    assert s*3<2 and 2*(H+t-1)<2 and 0<s<1 and 0<t<1
    print(k, 'remaining',len(points),'target hits',hits,'payoff >',c)
    factor*=1+8/c
    points=[q for q in points if q[0]!=k]
assert all(l!=2 for _,_,l,_,_ in points)
assert 5*10**16*factor<8*10**33
assert 278*8*10**33*Q(4,10**37)<Q(9,10)
assert 300**2*2*Q(4,10**37)<Q(1,10)**2
print('PASS: E[D] > 4 * 10^-37, hence gap >= (sin(2 theta)+cos(2 theta)-1) * 10^-37.')

planes=[((1,2,3),(1,17,8),8),((1,2,4),(-17,-11,3),3),
        ((1,3,4),(87,-50,-277),1),((2,3,4),(40,-15,42),42)]
for T,z,g in planes:
    assert all(dot(z,v[i])==d[i]*g for i in T)
    assert sq(z)<=86798*g*g
    if T==(1,3,4):
        assert sq(z)==86798
        assert all(dot(z,cross(v[i],v[j]))>0 for i,j in ((1,3),(3,4),(4,1)))
print("PASS: minimum squared distance among triangles = 1/86798.")

# Isolate the polynomial root and the resulting sharp feedback gain.
from math import isqrt
def poly(x):
    return 4+68*x-85*x*x-68*x**3
lo,hi=Q('0.59541745345497'),Q('0.59541745345499')
assert poly(lo)>0>poly(hi)
def sqrtbounds(r):
    d=10**18
    j=isqrt(r.numerator*d*d//r.denominator)
    return Q(j,d),Q(j+1,d)
def first(c):
    return sqrtbounds(1-c*c)
def second(c):
    return first((8*c+1)/9)
assert Q('0.00883770176448') < (first(hi)[0]-second(lo)[1])/4
assert (first(lo)[1]-second(hi)[0])/4 < Q('0.00883770176451')
print("PASS: 0.00883770176448 < maximum gain < 0.00883770176451.")
