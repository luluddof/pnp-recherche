# exactlb.refute must NOT refute count vectors realised by actual decompositions
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'/home/user/pnp-recherche/code/gen31/a6b')
from exactlb import refute, parse
R=[parse(q) for q in '123|456,125|346,134|256,13|2456,14|2356'.split(',')]
bad=[]
for n in range(2,8):
    vecs=[(n,0,0,0,0),(0,n,0,0,0),(0,0,n,0,0),(0,0,0,n*n,0),(0,0,0,0,n*n)]+[(n,0,m,0,0) for m in range(1,n)]+[(0,n,m,0,0) for m in range(1,n)]
    for v in vecs:
        if refute(R,v,n) is not None: bad.append((n,v))
print('unsound refutations:',bad)
