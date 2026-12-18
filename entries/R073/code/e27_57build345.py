import e27_57gen as g
from e27_57extra import *
def stronger(bits):return np.vstack([cond(bits),extra(1)])
g.cond=stronger
for h in (3,4,5):g.build(h,6)
