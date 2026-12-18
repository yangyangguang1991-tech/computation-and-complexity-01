from itertools import combinations
from fractions import Fraction
from math import comb
from pathlib import Path
import json, hashlib

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

path=Path(__file__).resolve().parents[1]/'code'
res={}
# Audit the 1,024-site example without importing the original generator.
# A syndrome lies in U iff its low 364 bits are zero. Enumerate all single
# and double errors and check row commutation and rank directly.
mat=(path/'gap_matrix.json').read_bytes()
mh=hashlib.sha256(mat).hexdigest()
assert mh=='a57693c8e6c6a83fac02efcc12a2b07cc74ff05412e7678a119ba963814b8c01'
o=json.loads(mat)
n=o['n']; g=[int(a,16) for a in o['rows']]
assert n==1024 and o['m']==11 and len(g)==375
mask=(1<<n)-1
pivots={}
for i,a in enumerate(g):
    sym=((a&mask)<<n)+(a>>n)
    assert all((sym&b).bit_count()%2==0 for b in g[:i])
    while a and a.bit_length() in pivots:
        a^=pivots[a.bit_length()]
    assert a
    pivots[a.bit_length()]=a
columns=[sum(((a>>i)&1)<<j for j,a in enumerate(g)) for i in range(2*n)]
copies=[]
hits=set()
tagmask=(1<<364)-1
for i in range(n):
    a,b=columns[i],columns[n+i]
    v=(a,b,a^b)
    for u in v:
        assert u
        if not (u&tagmask): hits.add(u>>364)
        for h in copies:
            s=h^u
            assert s
            if not (s&tagmask): hits.add(s>>364)
    copies.extend(v)
assert hits==set(range(1029,2048))
res.update(matrix_sha256=mh,rank=len(pivots),logical_qubits=n-len(pivots),commuting_pairs=comb(len(g),2),single_and_double_labels=3*n+9*comb(n,2),target_hits=len(hits),unused_in_upper_half=sorted(set(range(1024,2048))-hits))
out=json.dumps(res,indent=2)
print(out)
assert res['target_hits']==1019 and res['rank']==375
