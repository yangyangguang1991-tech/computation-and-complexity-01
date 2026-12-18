"""A second check via Pauli strings, commutator orbits and real Walsh matrices."""
from pathlib import Path
from itertools import product
import json,hashlib,sys,subprocess,tempfile,shutil
if not __debug__: raise RuntimeError('Do not use -O')
here=Path(__file__).resolve().parent
def read(name):return json.loads((here/name).read_text(encoding='utf8'))
z=read('domination_witness.json')
# Strings use I X Z Y for 0 1 2 3 respectively. Add labels without phases.
def flip(P,Q):return sum(i!=0 and j!=0 and i!=j for i,j in zip(P,Q))%2
def add(P,Q):return tuple(i^j for i,j in zip(P,Q))
def allwords(rows):
 S={tuple([0]*26)}
 for u in rows:S.update({add(v,u) for v in S})
 return S
def synd(rows,E):return tuple(flip(P,E) for P in rows)
def detA(A):
 # Integer fraction-free elimination with optional row exchanges
 A=[row[:] for row in A]
 d=1;s=1
 for i in range(len(A)-1):
    if A[i][i]==0:
        j=next((j for j in range(i+1,len(A)) if A[j][i]),None)
        if j is None:return 0
        A[i],A[j]=A[j],A[i];s=-s
    a=A[i][i]
    for j in range(i+1,len(A)):
        b=A[j][i]
        for k in range(i+1,len(A)):
            h=A[j][k]*a-A[i][k]*b
            assert h%d==0
            A[j][k]=h//d
    d=a
 return s*A[-1][-1]
def pat(v):return tuple((v>>i&1)+2*(v>>(i+26)&1) for i in range(26))
def supp(G,x):return tuple(x if i in G else 0 for i in range(26))
A,B=[[pat(v) for v in z['tests'][name]['rows']] for name in ['plus','minus']]
assert A==[supp(g,x) for g in z['groups'] for x in (1,2)]
assert add(A[1],A[3])==B[0] and all(x in (0,2) for x in B[0])
E=[supp([i],x) for i in range(26) for x in (1,2,3)]
P=[supp(g,x) for g in z['pairs'] for x in (1,2)]
for R,expected in ((A,9),(B,63)):
 assert not any(flip(U,V) for U in R+P for V in R+P)
 assert len(allwords(R+P))==4096
 S={synd(R,U) for U in E}
 assert len(S)==expected and (0,)*6 not in S
# Build real Walsh transformation on the six logical bits. Negative XX & ZZ map to the listed translations.
def dot(x,y):return (x&y).bit_count()%2
def T(y):return y^((y&21)<<1)
H=[[(-1)**dot(a,T(b)) for b in range(64)] for a in range(64)]
assert abs(detA(H))==8**64
dets=[]
for i,j in z['pairs']:
 g=z['pairs'].index([i,j])
 for v in (1,2,3):
    assert synd(A,supp([i],v))==synd(A,supp([j],v))
    assert synd(B,supp([i],v))==synd(B,supp([j],v))
    m=v<<(2*g)
    tr=m^((m>>1)&21)
    assert all(H[a^tr][b]==H[a][b]*(-1)**dot(b,m) for a in range(64) for b in range(64))
    # Determinant of the matrix of Z_m H-H Z_m, before normalizing Walsh.
    C=[[(((-1)**dot(a,m))-((-1)**dot(b,m)))*H[a][b] for b in range(64)] for a in range(64)]
    d=abs(detA(C));assert d==2**224
    dets.append(str(d))
# Every orbit under B on the 64 A-labels has size 16. Compute how many meet positive layers.
D={synd(A,u) for u in allwords(B)}
G={synd(A,u) for u in E}|{(0,)*6}
O=set(product(range(2),repeat=6));hits=[]
while O:
 x=min(O);orb={add(x,u) for u in D};O-=orb
 assert len(orb)==16
 hits.append(len(orb&G))
assert sum(hits)==10 and max(hits)<16
assert z['S_dimension_from_proof']==(64+len(G)+1)*2**20
res=dict(orbit_intersections=hits,determinants=dets,Walsh_order=64)
(here/'domination_cross.json').write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
print('Independent Pauli strings and integer Walsh determinants OK:',hits)
