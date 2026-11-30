import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from math import factorial
N=14; ps.setN(N)
d=[int(v) for v in json.load(open('dl/A090238/entry.json'))[0]['data'].split(',')]
F1=[factorial(i) if i>=1 else 0 for i in range(N)]
cols=[one()]
for k in range(1,N): cols.append(mul(cols[-1],F1))
flat=[cols[k][n] for n in range(N) for k in range(n+1)]
m=min(len(d),len(flat)); print('A090238', flat[:m]==d[:m], m)
