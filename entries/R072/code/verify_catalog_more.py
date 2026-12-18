"""An eight-input product formula with 69 terms, including nine disjoint pairs."""
from itertools import product,combinations
import json
if not __debug__:raise RuntimeError("Run without -O")
X={tuple(map(int,w)) for w in """
10000001 20012120 20021210 10102201 20120021 20200112
20211002 20222221 21012212 11021122 21100220 21111112
21122000 21201011 21210101 11222222 22000000 22011221
22022111 22102022 12111110 22120202 22201100 12210010
00012211 00110122 00121012 00201220 00210011 00222100
01002010 01010200 01102202 01111021 01120111 01201102
02000212 02012002 02021120 02120020 02202121 02221201
""".split()}
def test(S,d,h):
    for z in product(range(2),repeat=d):
        assert sum(all(x!=y for x,y in zip(z,w)) for w in S)%2==int(sum(z)%3!=h)
assert len(X)==42
test(X,8,0)
p=[0,1,2,4,3,6,5,7]
v=[1,0,2,1,0,0,1,0]
Y={tuple((x[i]+a)%3 for i,a in zip(p,v)) for x in X}
test(Y,8,2)
assert len(X&Y)==15
W=sorted(((2 if w in X&Y else 1 if w in X else 0),)+w for w in X|Y)
assert len(W)==69
test(W,9,0)
pairs=[(i,j) for i,j in combinations(range(len(W)),2) if W[i][2:]==W[j][2:]]
assert len(pairs)==9 and len(set(x for p in pairs for x in p))==18
assert all(W[i][0]!=W[j][0] and W[i][1]!=W[j][1] for i,j in pairs)
# Codomain elements 1,w,w^2 are encoded as 1,2,3 in the binary basis.
images=[]
for i,j in pairs:
    x,y=W[i],W[j]
    B=[(int(k!=x[1])*(1+(-x[0])%3))^(int(k!=y[1])*(1+(-y[0])%3)) for k in range(3)]
    assert sorted(B)==[1,2,3] and B[0]^B[1]==B[2]
    images.append(B)
q=10**7
lo=16889135
def poly(x):return x**8-9*x*q**7-51*q**8
assert poly(lo)<0<poly(lo+1)
print(json.dumps({"status":"ok","M8_upper":69,"overlap":15,"pairs_zero_indexed":pairs,
                  "recurrence_weights":[51,9],"rate_bracket_numerators":[lo,lo+1],"rate_denominator":q,"linear_map_images":images,"word_list":["".join(map(str,w)) for w in W]}))
