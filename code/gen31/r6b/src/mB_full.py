# G31-R6b: FULL m(B) = min over ALL 3,375,360 labelled 132-graphs A of nu(A∩B) (cap 24), for ALL 2211 maximal-131 reps B.
# Same logic as R6's mB_r6.py 'm' mode, without sampling.
# usage: mB_full.py wid W -> reps i with i%W==wid; resumable (skips reps already in logs/mB_w*.log)
# One line per rep: i <i> m <m> ref_d <d> ref_m <m_ref> n_at_min <n> ok <0/1> t <s>
import numpy as np, sys, time, glob, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r6lib import *; from r6match import *
W0 = '/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31'
R = load_their(W0 + '/a3/max131_all.pkl', 6)
ref = {int(l.split()[0]): (int(l.split()[2]), int(l.split()[3])) for l in open('/home/user/pnp-recherche/code/gen31/a3b/res/dist131_all.txt')}
assert len(R) == 2211 and sorted(ref) == list(range(2211))
wid, W = int(sys.argv[1]), int(sys.argv[2])
LOG = W0 + '/r6b/logs'
done = set()
for fn in glob.glob(LOG + '/mB_w*.log'):
    for l in open(fn):
        if l.startswith('i '): done.add(int(l.split()[1]))
todo = [i for i in range(2211) if i % W == wid and i not in done]
Bm = np.load(W0 + '/r6/Bm132.npy', mmap_mode='r'); Bm = np.ascontiguousarray(Bm)
assert Bm.shape == (3375360, 32)
lr = edge_lr(6)
log = open(f'{LOG}/mB_w{wid}.log', 'a')
print('start', wid, W, 'todo', len(todo), flush=True)
for i in todo:
    t = time.time(); assert R[i].sum() == 131
    Am = masks(R[i][None, :], lr, 32)[0]
    nu = nu_many(Am, Bm, 32, 24, True); assert nu.min() >= 0 and len(nu) == 3375360
    mn = int(nu.min()); ok = int(mn == ref[i][1])
    if mn < 23 or not ok: print('CRITICAL', i, mn, ref[i], flush=True)
    log.write(f'i {i} m {mn} ref_d {ref[i][0]} ref_m {ref[i][1]} n_at_min {int((nu==mn).sum())} ok {ok} t {time.time()-t:.1f}\n'); log.flush()
print('worker done', wid, flush=True)
