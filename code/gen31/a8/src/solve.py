import numpy as np, time, sys, json
from snlib import *
from enc import *
from pysat.solvers import Solver
def sim_suffix(S,layers):
    return apply_layers(S.copy(),layers,uniq=False)
def untangle(n,comps):
    m=list(range(n)); out=[]
    for a,b in comps:
        a2,b2=m[a],m[b]
        if a2<b2: out.append((a2,b2))
        else:
            out.append((b2,a2)); m[a],m[b]=b2,a2
    return out
def layers_from_comps_by_layer(n,prefix_layers,p,suffix_layers):
    # returns standard layers (layer structure preserved: each original layer maps to one layer)
    m=list(range(n)); res=[]
    gen=[[(p[i],p[j]) for i,j in lay] for lay in prefix_layers]+[list(l) for l in suffix_layers]
    for lay in gen:
        out=[]
        for a,b in lay:
            a2,b2=m[a],m[b]
            if a2<b2: out.append((a2,b2))
            else: out.append((b2,a2)); m[a],m[b]=b2,a2
        res.append(sorted(out))
    return res
def cegar(n,S,d,solver='cadical195',sym=True,m0=200,batch=100,tlimit=540,seed=0,log=print,halve=True):
    t0=time.time()
    Sfull=S
    if sym and halve:
        S=half_by_symmetry(S,n); log(f'halved by symmetry: {len(Sfull)} -> {len(S)}')
    E=Enc(n,d,sym=sym)
    rng=np.random.default_rng(seed)
    a,b=ctz_clo(S,n); w=n-a-b
    uns=S[w>0]
    log(f'n={n} d={d} outputs={len(S)} unsorted={len(uns)} sumw={int(w[w>0].sum())} maxw={w.max()}')
    order=np.argsort(-w[w>0]+rng.random(len(uns)))
    first=uns[order[:m0]]
    sol=Solver(name=solver)
    ptr=0
    def flush():
        nonlocal ptr
        for c in E.cl[ptr:]: sol.add_clause(c)
        ptr=len(E.cl)
    added=0; nclauses=0
    for x in first:
        for c in E.add_output(int(x)): sol.add_clause(c); nclauses+=1
        added+=1
    flush()
    it=0
    while True:
        it+=1
        import threading
        tm=threading.Timer(max(1,tlimit-(time.time()-t0)),lambda: sol.interrupt()); tm.start()
        r=sol.solve_limited(expect_interrupt=True)
        tm.cancel()
        if r is None:
            log(f'TIMEOUT in solve, {time.time()-t0:.1f}s'); sol.delete(); return 'TIMEOUT'
        if not r:
            log(f'UNSAT after {added} outputs, {time.time()-t0:.1f}s'); sol.delete(); return None
        suf=E.decode(sol.get_model())
        R=sim_suffix(Sfull,suf)
        bad=Sfull[~is_sorted_vec(R,n)]
        log(f'it {it}: added={added} clauses~{nclauses+len(E.cl)} bad={len(bad)} t={time.time()-t0:.1f}s')
        if len(bad)==0:
            sol.delete(); return suf
        if time.time()-t0>tlimit:
            log('time limit'); sol.delete(); return 'TIMEOUT'
        pick=bad[rng.permutation(len(bad))[:batch]]
        for x in pick:
            for c in E.add_output(int(x)): sol.add_clause(c); nclauses+=1
            added+=1
        flush()
