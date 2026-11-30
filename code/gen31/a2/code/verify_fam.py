# independent verification of the constructions with the brute-force backtracking checker (check.py), no DP / no SAT
import sys, itertools, json
from check import valid
from cycfam2 import guessMC
def colouring(w,m):
    n=len(w); return {(i,j):(0 if (w[i]-w[j])%m in (0,1,m-1) else 1) for i,j in itertools.combinations(range(n),2)}, n
amax=int(sys.argv[1]); bmax=int(sys.argv[2])
out={}
for a in range(3,amax+1):
    for b in range(3,bmax+1):
        w,m=guessMC(a,b); col,n=colouring(w,m)
        r=valid(col,n,('MC',a),b)
        r3=valid(col,n,('K',a),b) if a<=4 else ('skip',)
        print('MC%d AP%d n=%d'%(a,b,n), 'R_ord >= %d'%(n+1), 'MC-check',r, 'K_a-check',r3, ''.join(chr(65+x) for x in w), flush=True)
        out['%d,%d'%(a,b)]=''.join(chr(65+x) for x in w)
json.dump(out,open('../mc_words.json','w'),indent=0)
