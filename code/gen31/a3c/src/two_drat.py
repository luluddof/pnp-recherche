# G31-A3c: DRAT certification of A3b step 9b (pure (132,130) case), all 40,281 instances.
# Clause generation is copied VERBATIM from code/gen31/a3b/src/q7two.py (as run by run_two.sh:
#   q7two.py <ai> 0 6 ../res/two_main 305 kmt  -> TOT=305, RELAX=False, MAXI=False, THIRD=False, ENC=kmtotalizer;
#   exception: ai=0 was run with the default seqcounter encoding, see a3b/res/two_main.log line 1).
# Instead of pysat cadical195, each CNF is dumped to DIMACS, solved by external cadical 3.1.0 with a DRAT proof,
# and the proof is checked with drat-trim; CNF and proof are deleted after "s VERIFIED".
# usage:
#   python3 two_drat.py dry  OUTDIR            # enumerate only: per (ai,k,c) cand counts, per-ai counts, 'bad' count
#   python3 two_drat.py run  OUTDIR W w        # worker w of W: processes global ids g with g%W==w, skips done ids
#   python3 two_drat.py one  OUTDIR g1,g2,..   # dump CNFs of global ids to OUTDIR/one_<g>.cnf (for re-checks)
# Global id g: position in the enumeration order ai=0..121, k=0..5, c=0..1, cand order (as in q7two.py).
import sys,os,time,pickle,hashlib,subprocess,glob,numpy as np
A3B_SRC='/home/user/pnp-recherche/code/gen31/a3b/src'
DATA='/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3b'
CADICAL='/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen24/g24d/ext/cadical/build/cadical'
DRATTRIM='/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a7/bin/drat-trim'
sys.path.insert(0,A3B_SRC)
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool,CNF
MODE=sys.argv[1]; OUT=sys.argv[2]
if MODE=='run': W=int(sys.argv[3]); WI=int(sys.argv[4])
if MODE=='one': GONE={int(t) for t in sys.argv[3].split(',')}
TOT=305; RELAX=False; MAXI=False; THIRD=False
def ENC_FOR(ai): return EncType.seqcounter if ai==0 else EncType.kmtotalizer
N6=192; E6,idx6=eindex(6); E7,idx7,S7=squares(7); N7=len(E7); SQ7=np.array(S7)
dir7=np.array([(u^v).bit_length()-1 for u,v in E7])
P=np.load(DATA+'/P6.npy')
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N6)],dtype=np.uint8); R.append(x)
    return R
R=load(DATA+'/q6orb132_good.pkl'); assert len(R)==122
L=[]; ORB=[]
for oi,x in enumerate(R):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]; u_=np.unique(im,axis=0); L.append(u_); ORB+=[oi]*len(u_)
L=np.concatenate(L); ORB=np.array(ORB); assert len(L)==3375360
half0=np.array([e for e,(u,v) in enumerate(E6) if u<32 and v<32]); assert len(half0)==80
E5,idx5=eindex(5); assert [E6[e] for e in half0]==E5
keysH=np.packbits(L[:,half0],axis=1)
order=np.lexsort(keysH.T[::-1]); ks=keysH[order]
def find(key):
    kt=tuple(key)
    a,b=0,len(ks)
    while a<b:
        m=(a+b)//2
        if tuple(ks[m])<kt: a=m+1
        else: b=m
    start=a; b=len(ks)
    while a<b:
        m=(a+b)//2
        if tuple(ks[m])<=kt: a=m+1
        else: b=m
    return order[start:a]
def compress(u,k): return (u&((1<<k)-1))|((u>>(k+1))<<k)

# ---------------- run bookkeeping ----------------
os.makedirs(OUT,exist_ok=True)
def done_ids():
    s=set()
    for fn in glob.glob(OUT+'/log_w*.txt'):
        for l in open(fn):
            t=l.split()
            if len(t)>8 and (t[8]=='VERIFIED' or t[6]=='TRIVIAL'): s.add(int(t[0]))
    return s
def stop(msg):
    open(OUT+'/STOP','a').write(msg+'\n'); print('STOP',msg,flush=True); sys.exit(2)
if MODE=='run':
    if os.path.exists(OUT+'/STOP'): print('STOP file present, exiting'); sys.exit(2)
    DONE=done_ids(); LOG=open(OUT+f'/log_w{WI}.txt','a'); TMP=OUT+f'/tmp_w{WI}'; os.makedirs(TMP,exist_ok=True)
    print('worker',WI,'of',W,'already done (all workers):',len(DONE),flush=True)
dry_rows=[]; per_ai={}; nbad=0

def process(g,ai,k,c,hi,cls,bad,reason):
    """run mode: solve + check one instance and log it"""
    if bad:
        LOG.write(f'{g} {ai} {k} {c} {int(hi)} - TRIVIAL {reason} {time.strftime("%H:%M:%S")}\n'); LOG.flush(); return
    cnf=TMP+'/inst.cnf'; prf=TMP+'/inst.drat'
    CNF(from_clauses=cls).to_file(cnf)
    sha=hashlib.sha256(open(cnf,'rb').read()).hexdigest()
    t0=time.time()
    p=subprocess.run([CADICAL,'-q',cnf,prf],capture_output=True,text=True,timeout=7200)
    ts=time.time()-t0
    if p.returncode==10:
        fd=OUT+f'/fail_{g}'; os.makedirs(fd,exist_ok=True); os.rename(cnf,fd+'/inst.cnf'); open(fd+'/cadical.out','w').write(p.stdout)
        LOG.write(f'{g} {ai} {k} {c} {int(hi)} {sha} SAT {ts:.2f} - - - {time.strftime("%H:%M:%S")}\n'); LOG.flush()
        stop(f'SAT instance g={g} ai={ai} k={k} c={c} hi={hi}; model in {fd}/cadical.out')
    if p.returncode!=20:
        fd=OUT+f'/fail_{g}'; os.makedirs(fd,exist_ok=True); os.rename(cnf,fd+'/inst.cnf'); open(fd+'/cadical.out','w').write(p.stdout+p.stderr)
        LOG.write(f'{g} {ai} {k} {c} {int(hi)} {sha} SOLVER_RC{p.returncode} {ts:.2f} - - - {time.strftime("%H:%M:%S")}\n'); LOG.flush()
        stop(f'solver returned {p.returncode} on g={g}')
    psize=os.path.getsize(prf)
    t1=time.time()
    q=subprocess.run([DRATTRIM,cnf,prf,'-t','20000'],capture_output=True,text=True,timeout=25000)
    tc=time.time()-t1
    ok=any(l.strip()=='s VERIFIED' for l in q.stdout.splitlines())
    res='VERIFIED' if ok else 'NOT_VERIFIED'
    LOG.write(f'{g} {ai} {k} {c} {int(hi)} {sha} UNSAT {ts:.2f} {res} {tc:.2f} {psize} {time.strftime("%H:%M:%S")}\n'); LOG.flush()
    if not ok:
        fd=OUT+f'/fail_{g}'; os.makedirs(fd,exist_ok=True); os.rename(cnf,fd+'/inst.cnf'); os.rename(prf,fd+'/inst.drat')
        open(fd+'/drat-trim.out','w').write(q.stdout+q.stderr)
        stop(f'drat-trim did not verify g={g} ai={ai} k={k} c={c} hi={hi}; files in {fd}')
    os.remove(prf); os.remove(cnf)

g=-1
for ai in range(122):
  ENC=ENC_FOR(ai)
  x=R[ai]; ninst=0
  for k in range(6):
      kk=[i for i in range(6) if i!=k]
      def phi(v,c): return sum(((v>>i)&1)<<kk[i] for i in range(5))|(((v>>5)&1)<<6)|(c<<k)
      for c in range(2):
          X=np.zeros(80,dtype=np.uint8)
          for e,(u,v) in enumerate(E6):
              if x[e] and ((u>>k)&1)==c and ((v>>k)&1)==c: X[idx5[(compress(u,k),compress(v,k))]]=1
          cand=find(np.packbits(X)); cand=cand[ORB[cand]>=ai]
          gfirst=g+1
          mine=[]
          for j,hi in enumerate(cand):
              gg=gfirst+j
              if MODE=='dry': mine.append(j)
              elif MODE=='one' and gg in GONE: mine.append(j)
              elif MODE=='run' and gg%W==WI and gg not in DONE: mine.append(j)
          g+=len(cand); ninst+=len(cand)
          if MODE=='dry': dry_rows.append((ai,k,c,len(cand)))
          if not mine: continue
          fixedmask=np.zeros(N7,dtype=bool); val=np.zeros(N7,dtype=np.int8)
          for e,(u,v) in enumerate(E7):
              if u<64 and v<64: fixedmask[e]=True
              if ((u>>k)&1)==c and ((v>>k)&1)==c: fixedmask[e]=True
          valA=np.zeros(N7,dtype=np.int8)
          for e,(u,v) in enumerate(E6):
              if x[e]: valA[idx7[(u,v)]]=1
          mapH=np.array([idx7[tuple(sorted((phi(u,c),phi(v,c))))] for (u,v) in E6])
          varE=np.nonzero(~fixedmask)[0]; assert len(varE)==144
          vid=-np.ones(N7,dtype=np.int64); vid[varE]=np.arange(1,145)
          dmask=[(dir7==j) for j in range(7)]
          fmask=[[np.array([((u>>j)&1)==d and ((v>>j)&1)==d for (u,v) in E7]) for d in range(2)] for j in range(7)]
          dvars=[[int(vid[e]) for e in varE if dir7[e]==j] for j in range(7)]
          fvars=[[[int(vid[e]) for e in varE if fmask[j][d][e]] for d in range(2)] for j in range(7)]
          sqvar=[[int(vid[e]) for e in SQ7[s] if not fixedmask[e]] for s in range(len(SQ7))]
          for j in mine:
              hi=cand[j]; gg=gfirst+j
              hv=L[hi]; hval=np.zeros(N7,dtype=np.int8); hval[mapH[hv==1]]=1
              val=np.maximum(valA,hval)
              assert val.sum()==264-int(X.sum())
              sv=val[SQ7]; sf=fixedmask[SQ7]
              dead=np.any(sf&(sv==0),axis=1)
              cls=[]
              for s in np.nonzero(~dead)[0]:
                  assert sqvar[s], 'fixed C4'
                  cls.append([-v for v in sqvar[s]])
              pool=IDPool(start_from=145); enc=ENC
              nfix=int(val.sum()); bad=False; reason=''
              cls+=CardEnc.equals([int(vid[e]) for e in varE],bound=TOT-nfix,vpool=pool,encoding=enc).clauses
              for jj in range(7):
                  fj=int(val[dmask[jj]].sum()); vj=dvars[jj]
                  if jj==6 or jj==k:
                      if 43-fj<0 or 43-fj>len(vj): bad=True; reason=f'dir{jj}:fixed={fj},free={len(vj)},need_eq43'; break
                      cls+=CardEnc.equals(vj,bound=43-fj,vpool=pool,encoding=enc).clauses
                  elif 43-fj>len(vj): bad=True; reason=f'dir{jj}:fixed={fj},free={len(vj)},need_ge43'; break
                  elif 43-fj>0:
                      cls+=CardEnc.atleast(vj,bound=43-fj,vpool=pool,encoding=enc).clauses
                  for d in range(2):
                      ff=int(val[fmask[jj][d]].sum()); vf=fvars[jj][d]
                      if ff>132: bad=True; reason=f'facet{jj},{d}:fixed={ff}>132'
                      if vf and 132-ff<len(vf): cls+=CardEnc.atmost(vf,bound=max(132-ff,0),vpool=pool,encoding=enc).clauses
              if MODE=='dry':
                  if bad: nbad+=1; print('BAD',gg,ai,k,c,int(hi),reason,flush=True)
                  continue
              if MODE=='one':
                  CNF(from_clauses=cls).to_file(OUT+f'/one_{gg}.cnf'); print('wrote',OUT+f'/one_{gg}.cnf',ai,k,c,int(hi),'bad',bad,reason,flush=True); continue
              process(gg,ai,k,c,hi,cls,bad,reason)
  per_ai[ai]=ninst
  if MODE=='run': print('worker',WI,'finished ai',ai,time.strftime('%H:%M:%S'),flush=True)
if MODE=='dry':
    pickle.dump((dry_rows,per_ai,nbad),open(OUT+'/dry_enum.pkl','wb'))
    print('TOTAL instances',g+1,'bad',nbad)
if MODE=='run':
    print('worker',WI,'ALL DONE total ids',g+1,flush=True); open(OUT+f'/worker{WI}.finished','w').write(time.strftime('%c')+'\n')
