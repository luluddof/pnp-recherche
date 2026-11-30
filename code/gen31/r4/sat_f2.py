# Independent SAT encoding over F2: is Delta_{12|34|56} (n) a sum of k F5-terms with given type multiset?
import itertools, sys, time
from pysat.solvers import Cadical153
TYPES=['123|456','125|346','134|256','13|2456','14|2356']
def solve(n,types,tl=None):
    cnt=[0]; new=lambda: (cnt.__setitem__(0,cnt[0]+1), cnt[0])[1]
    cls=[]
    terms=[]
    for t in types:
        blocks=[[int(c)-1 for c in b] for b in TYPES[t].split('|')]
        tabs=[{idx:new() for idx in itertools.product(range(n),repeat=len(B))} for B in blocks]
        terms.append((blocks,tabs))
    for x in itertools.product(range(n),repeat=6):
        tgt= x[0]==x[1] and x[2]==x[3] and x[4]==x[5]
        prods=[]
        for blocks,tabs in terms:
            vs=[tab[tuple(x[j] for j in B)] for B,tab in zip(blocks,tabs)]
            p=new(); prods.append(p)
            for v in vs: cls.append([-p,v])
            cls.append([p]+[-v for v in vs])
        # xor chain
        acc=prods[0]
        for q in prods[1:]:
            r=new()
            cls += [[-r,acc,q],[-r,-acc,-q],[r,-acc,q],[r,acc,-q]]
            acc=r
        cls.append([acc] if tgt else [-acc])
    s=Cadical153(bootstrap_with=cls)
    res=s.solve(); s.delete(); return res
if __name__=='__main__':
    for n,k in [(2,1),(2,2),(3,2),(3,3),(4,3)]:
        t0=time.time(); sats=[]
        for ms in itertools.combinations_with_replacement(range(5),k):
            if solve(n,ms): sats.append(ms)
        print('n=%d k=%d SAT type-multisets: %s (%.1fs)'%(n,k,sats[:6] if len(sats)>6 else sats,time.time()-t0),len(sats),flush=True)
