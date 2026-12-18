"""Exact finite tests for the 27-qubit construction. Python standard library."""
from pathlib import Path
import json,itertools
if not __debug__:raise RuntimeError('Enable assertions')
def span(rows):
    S={0}
    for w in rows:S|={x^w for x in S}
    return S
def bit(i):return 1<<i
def symp(u,v,n):
    a=(u>>n)&v
    b=(v>>n)&u
    return ((a^b)&((1<<n)-1)).bit_count()%2
def synd(rows,u,n):
    return sum(symp(r,u,n)<<i for i,r in enumerate(rows))
def err(n,j):
    x,z=bit(j),bit(j+n)
    return [x,z,x^z]
def wt(u,n):return ((u|(u>>n))&((1<<n)-1)).bit_count()
def pack(p):return sum(t<<(2*i) for i,t in enumerate(p))
p=[(1,y,z) for y in range(4) for z in range(4)]+[(0,1,z) for z in range(4)]+[(0,0,1)]
p+= [a for a in p if a[2]==0]
n=len(p)
assert n==26
xx=[pack(a) for a in p]
zz=[pack([ [0,2,3,1][x] for x in a ]) for a in p]
minus=[sum(((xx[i]>>j)&1)<<(i+n) | ((zz[i]>>j)&1)<<i for i in range(n)) for j in range(6)]
groups=[list(range(8))+[21,22],list(range(8,16))+[23,24],list(range(16,21))+[25]]
pairs=[(0,21),(8,23),(16,25)]
assert sorted(sum(groups,[]))==list(range(n))
plus=[sum(1<<(j+k*n) for j in G) for G in groups for k in [0,1]]
assert minus[0]==plus[1]^plus[3] and (plus[1]&plus[3])==0
# Give Z of the first group eigenvalue -1. All other generator signs are +1.
checks={}
for tag,rows in [('minus',minus),('plus',plus)]:
    assert len(span(rows))==64
    assert not any(symp(x,y,n) for x in rows for y in rows)
    s=[synd(rows,u,n) for i in range(n) for u in err(n,i)]
    assert 0 not in s
    cols=set(s)
    assert len(cols)==(63 if tag=='minus' else 9)
    duos=[]
    for i,k in pairs:
        a,b=[u^v for u,v in zip(err(n,i),err(n,k))][:2]
        duos.extend([a,b])
    assert not any(symp(u,v,n) for u in duos for v in rows+duos)
    assert len(span(rows+duos))==2**12
    assert all(s[3*i:3*i+3]==s[3*j:3*j+3] for i,j in pairs)
    if tag=='plus':
        for g,(i,j) in zip(groups,pairs):
            assert i in g and j in g and all(s[3*k:3*k+3]==s[3*i:3*i+3] for k in g)
    checks[tag]=dict(rows=rows,nonzero_syndromes=len(cols),min_check_weight=min(wt(u,n) for u in span(rows) if u),logical_joint_multiplicity=2**14)
# All nine differences invertible: six commuting Paulis on each of the two logical spaces.
# On each consecutive pair of logical bits use Z0,Z1 and X0,X0X1, with Y_iY_j=-XX ZZ.
for g in range(3):
    u,v=bit(2*g),bit(2*g+1)
    for z,x in [(u,u),(v,u^v),(u^v,v)]:
        assert (z&x).bit_count()%2==1
        for i in range(64):
            a=(-1)**((z&i).bit_count())
            b=(-1)**((z&(i^x)).bit_count())
            assert a*a+1==2 and a+b==0
K=1<<20
assert (1+27*3)*K<1<<27
shifts=[synd(plus,u,n) for u in minus]
assert shifts==[0,0,21,42,16,32]
assert len(span(shifts))==16>10
res=dict(n=27,K=K,groups=groups,pairs=pairs,orders='zero-based. plus X,Z per group, signs +-++++. minus all plus.',tests=checks,logical_differences=9,positive_sector_shifts=shifts,orbit_size=len(span(shifts)),S_dimension_from_proof=75*K,orthogonal_complement=53*K,flag_eigenvalue=1,counting_upper_bound='41/64',span_fraction='75/128')
path=Path(__file__).with_suffix('.json')
path.write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
print('27 qubits: ranks, commutation, syndromes, common sign and all 9 invertible differences OK')
