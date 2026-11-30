# greedy minimal subfamily of R_max(P) on which Lemma KF (kfgen2, transversal X, small grid) gives exponent <= 0
import sys
from kfgen2 import best
from rmax import *
P=parse(sys.argv[1]); d=sum(len(J) for J in P); grid=int(sys.argv[2])
R=rmax(P,d); print(len(R),flush=True)
v=best(P,R,grid,True)[0]; print('full',v,flush=True)
if v>0: sys.exit()
i=0
while i<len(R):
    R2=R[:i]+R[i+1:]
    if best(P,R2,grid,True)[0]<=0: R=R2; print('drop ->',len(R),flush=True)
    else: i+=1
print('MINIMAL',len(R),[fmt(q) for q in R],flush=True)
