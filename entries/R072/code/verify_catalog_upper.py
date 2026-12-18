"""Independent check of a 41-term decomposition of T_8."""
from itertools import product
import json
if not __debug__:raise RuntimeError("Run without -O")
V=[4375,4507,4598,2483,4739,2766,4968,5086,5177,5415,3316,3545,3658,3754,3879,3890,6182,4108,4155,6357,63,1839,563,2095,5274,3351,5774,3607,3642,182,420,1912,2141,726,732,848,991,1040,1330,946,1175]
def decode(x):
    return tuple((x//(3**j))%3 for j in reversed(range(8)))
assert len(set(V))==len(V)==41 and all(0<=v<3**8 for v in V)
S=[decode(v) for v in V]
for x in product(range(3),repeat=8):
    r=sum(all(a!=b for a,b in zip(x,w)) for w in S)%2
    assert r==int(sum(x)%3!=0)
print(json.dumps({"status":"ok","rank_T8_upper":41,"nonzero_input_tuples":3**8,"witness":["".join(map(str,w)) for w in S]}))
