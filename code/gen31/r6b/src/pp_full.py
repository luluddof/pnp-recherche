# G31-R6b: FULL D x D pair search (step 9a), same logic as R6's pp131_r6.py (A over reps of D, B over all labelled images
# of D, profile filter a_k+b_k>=43 for all 6 directions, hit iff nu(A∩B)<=21, matching cap 22, every matching verified).
# usage: pp_full.py wid W   -> processes D[j] for j%W==wid; resumable: skips B orbits already in logs/pp_DxD_w*.log
# One log line per B orbit:  B <bi> orbsize <|o|> pairs <n> filtered <nf> hits <h> minnu <m or NA> t <s>
import numpy as np, sys, time, pickle, glob, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r6lib import *; from r6match import *
W0 = '/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31'
R = load_their(W0 + '/a3/max131_all.pkl', 6)
ref = {int(l.split()[0]): (int(l.split()[2]), int(l.split()[3])) for l in open('/home/user/pnp-recherche/code/gen31/a3b/res/dist131_all.txt')}
D = sorted(i for i in ref if ref[i][0] >= 3)
assert len(D) == 694 and len(R) == 2211
wid, W = int(sys.argv[1]), int(sys.argv[2])
LOG = W0 + '/r6b/logs'
done = set()
for fn in glob.glob(LOG + '/pp_DxD_w*.log'):
    for l in open(fn):
        if l.startswith('B '): done.add(int(l.split()[1]))
SA = D
SB = [b for j, b in enumerate(D) if j % W == wid and b not in done]
log = open(f'{LOG}/pp_DxD_w{wid}.log', 'a')
print('start wid', wid, 'W', W, '|SA|', len(SA), '|SB todo|', len(SB), 'already done (all workers)', len(done), flush=True)
P = eauts(6); lr = edge_lr(6); E = my_edges(6)
D1 = np.zeros((192, 6), dtype=np.int64)
for e, (u, v) in enumerate(E): D1[e, (u ^ v).bit_length() - 1] = 1
Ax = np.array([R[i] for i in SA]); Am = masks(Ax, lr, 32); Ap = Ax.astype(np.int64) @ D1
assert np.all(Ax.sum(1) == 131)
for bi in SB:
    t = time.time(); npairs = 0; nf = 0; hits = []; minnu = 99
    o = orbit(P, R[bi]); assert np.all(o.sum(1) == 131)
    Bm = masks(o, lr, 32); Bp = o.astype(np.int64) @ D1
    for a in range(len(SA)):
        sel = np.nonzero(np.all(Bp + Ap[a][None, :] >= 43, axis=1))[0]; npairs += len(o); nf += len(sel)
        if len(sel) == 0: continue
        nu = nu_many(Am[a], Bm[sel], 32, 22, True); assert nu.min() >= 0
        minnu = min(minnu, int(nu.min()))
        for j in np.nonzero(nu <= 21)[0]: hits.append((SA[a], bi, o[sel[j]].copy(), int(nu[j])))
    if hits:
        pickle.dump(hits, open(f'{LOG}/HITS_DxD_B{bi}.pkl', 'wb'))
        for h in hits[:20]: print('HIT!', h[0], h[1], 'nu', h[3], flush=True)
    log.write(f'B {bi} orbsize {len(o)} pairs {npairs} filtered {nf} hits {len(hits)} minnu {minnu if minnu<99 else "NA"} t {time.time()-t:.1f}\n'); log.flush()
print('worker done', wid, flush=True)
