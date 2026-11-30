import sys,time,itertools
from math import comb
Z=[1,2,4,7]; N=32; r=10; s=int(sys.argv[1])
PZ=[sum(1<<(x^z) for z in Z) for x in range(N)]
nA=0; tot=0; t0=time.time(); hist={}
def recA(A,last,U):
    global nA,tot
    if bin(U).count('1')>N-s: return
    if len(A)==r:
        nA+=1; f=N-bin(U).count('1'); hist[f]=hist.get(f,0)+1; tot+=comb(f-1,s-1); return
    for x in range(last+1,N):
        if x in Z: continue
        recA(A+[x],x,U|PZ[x])
recA([0],0,PZ[0]); print(nA,tot,hist,time.time()-t0)
