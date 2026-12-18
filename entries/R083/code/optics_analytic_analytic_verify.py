"""Integer verification of the perturbative mixed-band certificate.
Run with Python 3.10+ and no -O. No numerical libraries or LP solution required.
"""
from fractions import Fraction as F
from math import isqrt
import json
if not __debug__: raise RuntimeError("Assertions required")
D=10**70
W=10**12
N=90000
EPS=D//10**25

DATA=[
[[1150,126332737385962],[1179,-156062101891998],[1228,18569677251319],[1269,9810593823499],[1380,-8245279204827],[1460,14284335497931],[1550,-5490663732175],[1650,49142040897],[1750,2559743140619],[1870,-1280076694665],[2040,-201658734415],[2210,146465615959],[2380,19472114644],[2550,13749572025],[2720,-37436048321],[2890,47581474619],[3230,5507943757],[3400,-4233875949],[3740,4202994971],[3910,2006528198],[4080,1932987364],[4420,1061718251],[4590,1168364441],[4760,613710266],[4930,-122226113],[5100,-453274032],[5270,803466662],[5440,-572025798],[5610,-77983473]],
[[1400,127458357601007],[1413,-47968533255416],[1429,-100179473106404],[1478,12656307715260],[1519,3663277966720],[1570,4874596887380],[1630,-60473659070],[1800,487057573153],[2000,-117889430356],[2120,-54715672963],[2290,22583619273],[2460,156109135981],[2630,-98075272745],[2800,48845112595],[3140,-8792299404],[3310,-12828505213],[3480,-1904455670],[3650,5489379155],[3820,-4129053886],[3990,-1313473902],[4160,-2598521540],[4500,670229435],[4840,-594469567],[5010,-948970714],[5180,1428548023],[5350,525879669],[5520,-146251440],[5690,120751922],[5860,-176953392]],
[[1295,2659469848312346],[1299,-2832864248095333],[1308,-308963510691246],[1324,566463380076742],[1344,-88256734582839],[1373,-12554996138132],[1414,23038149195673],[1465,-14748447249845],[1525,7807179032757],[1605,4598294442528],[1695,-7042383612859],[1795,4625358127787],[1895,-107156440763],[2015,-607555406420],[2185,455696959908],[2355,-356902929099],[2525,124394009690],[2695,-60993268223],[2865,22169250179],[3035,-9527083266],[3205,-17379931439],[3375,32073272671],[3545,2332325987],[3715,2503832511],[3885,-4468294592],[4055,1390637045],[4225,6007934072],[4395,-3280478284],[4565,2196525090],[4735,-1521057232],[4905,1722486589],[5075,-1164017225],[5245,1003742793],[5415,-742946376],[5585,-336447902],[5755,288257309]]
]

def atan(n,m):
    return sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(m+1))

def sqlo(q):
    return F(isqrt(q.numerator*D*D//q.denominator),D)

def expb(x):
    assert 0<=x<=18
    s=v=F(1)
    for j in range(1,151):
        v*=x/j
        s+=v
    return s,s+2*v*x/151

lpi=sqlo(8*atan(5,55)-2*atan(239,54))
upi=sqlo(8*atan(5,54)-2*atan(239,55))+F(1,D)
def mills(x):
    v=s=x
    y=x*x/2
    for j in range(1,151):
        v*=-y/j
        s+=v/(2*j+1)
    L,U=expb(y)
    assert s<lpi
    return L*(lpi-s),U*(upi-s+v/301)

def assess(rows,minx):
    lo=hi=mass=F(0)
    for X,B in rows:
        assert isinstance(X,int) and isinstance(B,int) and minx<=X<=6000
        x,b=F(X,1000),F(B,W)
        l,h=mills(x)
        assert 0<l<h
        lo+=min(b*l,b*h)
        hi+=max(b*l,b*h)
        mass+=abs(b)*expb(x*x/4)[1]
    return lo,hi,mass

ranges=[assess(rows,x) for rows,x in zip(DATA,(1150,1400,1295))]
for a,b,c in ranges: print('mean and mass (display only)',float(a),float(b),float(c),flush=True)
assert len(ranges)==3 and all(lo>0 for lo,hi,mass in ranges)
assert 10000*F(21,50)<10001*ranges[0][0]**2
assert 10000*F(29,50)<10001*ranges[1][0]**2
assert ranges[0][2]<501 and ranges[1][2]<501 and ranges[2][2]<10001
cmin=ranges[2][0].numerator*10**5//ranges[2][0].denominator
assert 0<cmin and ranges[2][1]<F(cmin+2,10**5)
assert cmin==109308
margin=500
target=100000+cmin-margin
assert target==208808
# For n>N the bound for a column of mass M is M*U.
U=F(1001,1000*isqrt(isqrt(N**3)))
assert F(N,N-10)<F(1001,1000)**2
assert F(10001,10000)*2*(501*U)**2+10001*U<F(target,10**5)

def bounds(rows):
    # T_m/D approximates h_m at every knot. One local rounding per update.
    A=[x*(D//1000) for x,b in rows]
    B=[b for x,b in rows]
    err=EPS*sum(map(abs,B))
    prev=[0]*len(rows)
    curr=[D]*len(rows)
    root=0
    for n in range(1,N+1):
        assert max(map(abs,curr))<=10**6*D
        nxt=isqrt(n*D*D)
        v=sum(b*t for b,t in zip(B,curr))
        yield abs(v)+err,W*nxt
        if n<N:
            prev,curr=curr,[(x*t-root*p)//nxt for x,t,p in zip(A,curr,prev)]
            root=nxt

# Local recurrence residual at most 3*10^6/D.
# First 36 updates cost at most 7^36 times this by direct propagation.
# Later products are bounded in Euclidean norm by 2*sqrt(N+1).
assert 2*(isqrt(N+1)+1)*(2*7**36+N)*3*10**6<EPS
steps=0
for n,((a,d),(b,e),(c,f)) in enumerate(zip(*(bounds(rows) for rows in DATA)),1):
    assert d==e==f
    assert 100010*(a*a+b*b)+100000*c*d<target*d*d,n
    steps+=1
assert steps==N
print(json.dumps(dict(status="pass",degrees=N,margin=margin/100000,knots=[len(x) for x in DATA])))
# Price the small change to the weights in the final statement.
p,q=F(839,2000),F(1161,2000)
assert p+q==1 and q/F(29,50)==F(1161,1160)
assert p*F('1.15')+q*F('1.4')==F('1.295125')
assert F('1.1')**2/396 < F('0.005') - F('2.08808')/1160
assert (F('1.295125')-F('1.286'))/100==F('0.00009125')
print('PASS: using the companion single-band bound, gain exceeds 9.125 * 10^-5.')
