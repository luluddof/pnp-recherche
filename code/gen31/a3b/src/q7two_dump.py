# Pure (132,130) case: directions 7 (=Q7 bit 6) and k both have m=43 and facet pairs (132,130).
# Fix A = facet {x7=0} (132-orbit rep ai), F' = facet {x_k=c} = labelled 132-graph H (via map phi), compatible on the
# common Q5 {x7=0,x_k=c}. Remaining 144 Q7 edges are variables. Constraints: Q7 C4-free, |G|=305, m_7=m_k=43,
# m_j>=43 (other j), every facet <=132. UNSAT for all (ai,k,c,H) => pure (132,130) case impossible.
# args: ai k0 k1 out   (k over [k0,k1), both c)
import sys,time,pickle,numpy as np
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
AIS=[int(t) for t in sys.argv[1].split(',')]; TOT=int(sys.argv[5]) if len(sys.argv)>5 else 305; RELAX=TOT!=305; DSTEP=int(sys.argv[7]); OPT=sys.argv[6] if len(sys.argv)>6 else ''; MAXI='max' in OPT; THIRD='third' in OPT; ENC=EncType.totalizer if 'tot' in OPT else (EncType.kmtotalizer if 'kmt' in OPT else (EncType.cardnetwrk if 'cnw' in OPT else EncType.seqcounter)); k0=int(sys.argv[2]); k1=int(sys.argv[3]); outf=sys.argv[4]
N6=192; E6,idx6=eindex(6); E7,idx7,S7=squares(7); N7=len(E7); SQ7=np.array(S7)
dir7=np.array([(u^v).bit_length()-1 for u,v in E7])
P=np.load('../P6.npy')
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N6)],dtype=np.uint8); R.append(x)
    return R
R=load('../q6orb132_good.pkl')
L=[]; ORB=[]
for oi,x in enumerate(R):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]; u_=np.unique(im,axis=0); L.append(u_); ORB+=[oi]*len(u_)
L=np.concatenate(L); ORB=np.array(ORB)
# key of half x5=0 of each labelled H: edges of E6 with both endpoints <32 are exactly the first? compute explicitly
half0=np.array([e for e,(u,v) in enumerate(E6) if u<32 and v<32]); assert len(half0)==80
E5,idx5=eindex(5); assert [E6[e] for e in half0]==E5   # same ordering as standard Q5 edges
keysH=np.packbits(L[:,half0],axis=1)  # (n,10)
order=np.lexsort(keysH.T[::-1]); ks=keysH[order]
def find(key):
    # binary search rows equal to key
    lo,hi=0,len(ks)
    kt=tuple(key)
    import bisect
    # manual lexicographic binary search
    def less(i): return tuple(ks[i])<kt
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
for ai in AIS:
  x=R[ai]; out=[]; t=time.time(); ninst=0; nsat=0
  for k in range(k0,k1):
      kk=[i for i in range(6) if i!=k]
      def phi(v,c): return sum(((v>>i)&1)<<kk[i] for i in range(5))|(((v>>5)&1)<<6)|(c<<k)
      for c in range(2):
          # A_kc as standard Q5 graph
          X=np.zeros(80,dtype=np.uint8)
          for e,(u,v) in enumerate(E6):
              if x[e] and ((u>>k)&1)==c and ((v>>k)&1)==c: X[idx5[(compress(u,k),compress(v,k))]]=1
          cand=find(np.packbits(X)); cand=cand[ORB[cand]>=ai]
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
          # facets whose maximality is required: B={x7=1} and {x_k=1-c}
          maxf=[np.array([((u>>6)&1)==1 and ((v>>6)&1)==1 for (u,v) in E7]), np.array([((u>>k)&1)==1-c and ((v>>k)&1)==1-c for (u,v) in E7])]
          sq_in=[[s for s in range(len(SQ7)) if all(mf[e] for e in SQ7[s])] for mf in maxf]
          # subcube bounds (Q5<=56, Q4<=24) for subcubes containing variable edges
          import itertools
          subs=[]
          for nfree,bd in (((5,56),(4,24)) if MAXI else ()):
              for fixc in itertools.combinations(range(7),7-nfree):
                  for vals in range(1<<len(fixc)):
                      m_=np.array([all(((u>>fixc[i])&1)==((vals>>i)&1) and ((v>>fixc[i])&1)==((vals>>i)&1) for i in range(len(fixc))) for (u,v) in E7])
                      vv=[int(vid[e]) for e in varE if m_[e]]
                      if len(vv)>0: subs.append((m_,vv,bd))
          for hi in cand:
              ninst+=1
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
              if MAXI:
                  for fi,mf in enumerate(maxf):
                      sq_of_e={}
                      for s in sq_in[fi]:
                          for e in SQ7[s]: sq_of_e.setdefault(int(e),[]).append(s)
                      for e in np.nonzero(mf)[0]:
                          if fixedmask[e] and val[e]==1: continue
                          cl=[] if fixedmask[e] else [int(vid[e])]
                          sat_=False
                          for s in sq_of_e.get(int(e),[]):
                              oth=[f for f in SQ7[s] if f!=e]
                              if any(fixedmask[f] and val[f]==0 for f in oth): continue
                              vv=[int(vid[f]) for f in oth if not fixedmask[f]]
                              if not vv: sat_=True; break
                              if len(vv)==1: cl.append(vv[0]); continue
                              a_=pool.id(('mx',fi,int(e),int(s))); cl.append(a_)
                              for w_ in vv: cls.append([-a_,w_])
                          if sat_: continue
                          cls.append(cl)
                  for m_,vv,bd in subs:
                      ff=int(val[m_].sum())
                      if bd-ff<len(vv): cls+=CardEnc.atmost(vv,bound=max(bd-ff,0),vpool=pool,encoding=enc).clauses
              nfix=int(val.sum()); bad=False
              if RELAX:
                  cls+=CardEnc.atleast([int(vid[e]) for e in varE],bound=TOT-nfix,vpool=pool,encoding=enc).clauses
              else:
                  cls+=CardEnc.equals([int(vid[e]) for e in varE],bound=TOT-nfix,vpool=pool,encoding=enc).clauses
                  for j in range(7):
                      fj=int(val[dmask[j]].sum()); vj=dvars[j]
                      if j==6 or j==k:
                          if 43-fj<0 or 43-fj>len(vj): bad=True; break
                          cls+=CardEnc.equals(vj,bound=43-fj,vpool=pool,encoding=enc).clauses
                      elif 43-fj>len(vj): bad=True; break
                      elif 43-fj>0:
                          cls+=CardEnc.atleast(vj,bound=43-fj,vpool=pool,encoding=enc).clauses
                      for d in range(2):
                          ff=int(val[fmask[j][d]].sum()); vf=fvars[j][d]
                          if ff>132: bad=True
                          if vf and 132-ff<len(vf): cls+=CardEnc.atmost(vf,bound=max(132-ff,0),vpool=pool,encoding=enc).clauses
              if THIRD and not bad:
                  sels=[]
                  for r in range(6):
                      if r==k: continue
                      fr=int(val[dmask[r]].sum())
                      for d in range(2):
                          ff=int(val[fmask[r][d]].sum()); vf=fvars[r][d]
                          if ff+len(vf)<132 or fr>43: continue
                          sl=pool.id(('sel',r,d)); sels.append(sl)
                          if 132-ff>0: cls+=[cl+[-sl] for cl in CardEnc.atleast(vf,bound=132-ff,vpool=pool,encoding=enc).clauses]
                          if 43-fr<len(dvars[r]): cls+=[cl+[-sl] for cl in CardEnc.atmost(dvars[r],bound=43-fr,vpool=pool,encoding=enc).clauses]
                  cls.append(sels)
              if bad: continue
              from pysat.formula import CNF
              if ninst%DSTEP==1: CNF(from_clauses=cls).to_file(f'../cnf/two_{ai}_{k}_{c}_{ninst}.cnf')
              continue
              s=Solver(name='cadical195',bootstrap_with=cls); r=s.solve()
              if r:
                  nsat+=1; m=s.get_model(); g=val.copy(); g[varE]=[1 if m[i-1]>0 else 0 for i in range(1,145)]
                  ne,c4=check(7,[E7[e] for e in range(N7) if g[e]])
                  out.append((ai,k,c,int(hi),g)); print('SAT',ai,k,c,hi,'edges',ne,'C4',c4,flush=True)
                  if RELAX and nsat>=2: break
              s.delete()
          print('ai',ai,'k',k,'c',c,'cands',len(cand),'inst',ninst,'sat',nsat,round(time.time()-t,1),flush=True)
  pickle.dump(out,open(outf+f'_{ai}.pkl','wb'))
  open(outf+'.log','a').write(f'{ai} inst {ninst} sat {nsat} t {round(time.time()-t,1)}\n')
  print('done',ai,'inst',ninst,'sat',nsat,round(time.time()-t,1),flush=True)
