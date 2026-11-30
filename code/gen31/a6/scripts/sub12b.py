from moves2 import *
exec(open('scripts/sub12.py').read().split('from collections')[0].split('from moves2 import *')[1])
for drop in [('33split',),('42cross',)]:
    R=frozenset(Q for Q in Rm if typ(Q) not in drop)
    print(drop, prove(G,P,R))
