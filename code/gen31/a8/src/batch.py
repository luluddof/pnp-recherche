import sys,pickle,json,time; sys.path.insert(0,'.')
from solve import *
pk=sys.argv[1]; i0=int(sys.argv[2]); i1=int(sys.argv[3]); depth=int(sys.argv[4]); solver=sys.argv[5]; tl=int(sys.argv[6]); tag=sys.argv[7]
n,L,st=pickle.load(open(pk,'rb'))
for idx in range(i0,min(i1,len(st))):
    if L is None: Lp,comps,S=st[idx]; L6=Lp+[list(comps)]
    else: comps,S=st[idx]; L6=L+[list(comps)]
    assert is_sym_net(n,L6)
    p,c=optimize_window(S,n,iters=1,seed=idx)
    S2=permute_set(S,p,n)
    print(f'--- idx {idx} |S|={len(S)}',flush=True)
    suf=cegar(n,S2,depth-len(L6),solver=solver,m0=10**6,tlimit=tl,seed=idx)
    if isinstance(suf,list):
        net=layers_from_comps_by_layer(n,L6,p,suf)
        fn=f'../net{n}_{tag}_{idx}.json'; json.dump(net,open(fn,'w')); print('WROTE',fn,flush=True); break
    print('RESULT',idx,suf,flush=True)
