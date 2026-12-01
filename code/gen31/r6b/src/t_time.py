import time,sys; t0=time.time()
from two_r6 import *
print('load',time.time()-t0,flush=True)
ins_=instances(0); print('n inst ai0',len(ins_),time.time()-t0)
for (k,c,i) in ins_[:10]:
    t=time.time(); cls=encode(0,k,c,i,EncType.cardnetwrk); t1=time.time()
    s=Solver(name='glucose4',bootstrap_with=cls); r=s.solve(); t2=time.time(); s.delete()
    s=Solver(name='glucose4',bootstrap_with=cls,with_proof=True); r2=s.solve(); pr=s.get_proof(); t3=time.time(); s.delete()
    print(k,c,i,len(cls),'enc',round(t1-t,3),'solve',round(t2-t1,3),r,'proofsolve',round(t3-t2,3),r2,len(pr),flush=True)
