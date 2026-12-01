import time,sys,subprocess,os; t0=time.time()
from two_r6 import *
from pysat.formula import CNF
DT='/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a7/bin/drat-trim'
ins_=instances(0)
for (k,c,i) in ins_[:6]:
    t=time.time(); cls=encode(0,k,c,i,EncType.cardnetwrk)
    s=Solver(name='glucose4',bootstrap_with=cls,with_proof=True); r=s.solve(); pr=s.get_proof(); s.delete(); t1=time.time()
    f=CNF(from_clauses=cls); f.to_file('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b/tmp.cnf')
    open('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b/tmp.drat','w').write('\n'.join(pr)+'\n'); t2=time.time()
    o=subprocess.run([DT,'../tmp.cnf','../tmp.drat','-t','600'],capture_output=True,text=True).stdout; t3=time.time()
    print(k,c,i,r,'solve',round(t1-t,2),'write',round(t2-t1,2),'drat',round(t3-t2,2),[l for l in o.splitlines() if 'VERIFIED' in l or 'FAIL' in l],flush=True)
print(pr[-3:])
