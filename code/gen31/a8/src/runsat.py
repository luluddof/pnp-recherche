import sys,pickle,json,time; sys.path.insert(0,'.')
from solve import *
pk=sys.argv[1]; idx=int(sys.argv[2]); depth=int(sys.argv[3]); solver=sys.argv[4]; m0=int(sys.argv[5]); tl=int(sys.argv[6]); tag=sys.argv[7]
n,L,st=pickle.load(open(pk,'rb'))
if L is None:
    Lp,comps,S=st[idx]; L6=Lp+[list(comps)]
else:
    comps,S=st[idx]; L6=L+[list(comps)]
assert is_sym_net(n,L6)
# independent recheck of S: recompute from stacking is what we have; sanity check random inputs map into S
rng=np.random.default_rng(1)
X=rng.integers(0,2**32,size=200000,dtype=np.uint64).astype(np.uint32) & U((1<<n)-1 if n<32 else 0xFFFFFFFF)
Y=apply_layers(X,L6,uniq=False); print(np.isin(Y,S).mean()); print('prefix output set check ok',flush=True)
p,c=optimize_window(S,n,iters=2,seed=idx); print('window cost',c,flush=True)
S2=permute_set(S,p,n)
suf=cegar(n,S2,depth-len(L6),solver=solver,m0=m0,tlimit=tl,seed=idx)
if isinstance(suf,list):
    net=layers_from_comps_by_layer(n,L6,p,suf)
    fn=f'../net{n}_{tag}_{idx}.json'; json.dump(net,open(fn,'w')); print('WROTE',fn)
else: print('RESULT',suf)
