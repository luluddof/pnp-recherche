# G31-R6b: FULL step 9b with R6's own encoding (two_r6.encode: all 448 Q7 edges as variables, A and F' by unit clauses,
# C4 clauses, |G|=305, m_6=m_k=43, others >=43, 14 facets <=132; cardinality networks), solver glucose4 (pysat).
# ALL 40,281 instances (no sampling). Optional DRAT: glucose4 proof (with_proof=True) on the very same run, written next to
# the exact CNF that was solved, checked by drat-trim, both files deleted after the check.
# usage: two_full.py wid W drat(0/1)   -> global instance g with g%W==wid; resumable (skips (ai,k,c,i) already in logs).
# One log line per instance: I <g> <ai> <k> <c> <i> res <UNSAT|SAT> drat <VERIFIED|FAILED|-> nv <> ncl <> t <s>
import sys, os, time, glob, pickle, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from two_r6 import *   # R (122 reps), X6, ORB, instances(), encode(), E7, S7, N7 ...
W0 = '/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31'
LOG = W0 + '/r6b/logs'; TMP = W0 + '/r6b/tmp'; os.makedirs(TMP, exist_ok=True)
DT = W0 + '/a7/bin/drat-trim'
wid, W, DRAT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
INSTF = W0 + '/r6b/instances.pkl'
if os.path.exists(INSTF):
    ALL = pickle.load(open(INSTF, 'rb'))
else:
    ALL = []
    for ai in range(len(R)): ALL += [(ai, k, c, i) for (k, c, i) in instances(ai)]
    pickle.dump(ALL, open(INSTF + '.tmp%d' % wid, 'wb')); os.replace(INSTF + '.tmp%d' % wid, INSTF)
ref = pickle.load(open(W0 + '/a3b/res/count_two.pkl', 'rb'))
assert len(ALL) == 40281 and len(set(ALL)) == 40281
from collections import Counter
cnt = Counter(a for a, k, c, i in ALL); assert all(cnt[a] == so for a, s, so in ref) and len(ref) == 122
done = set()
for fn in glob.glob(LOG + '/two_w*.log'):
    for l in open(fn):
        if l.startswith('I '):
            p = l.split(); done.add(tuple(map(int, p[2:6])))
            if p[7] != 'UNSAT' or (p[9] not in ('VERIFIED', '-')): print('CRITICAL line in log:', l.strip(), flush=True)
if len(sys.argv) > 4:   # phase 2: fixed assignment file g -> worker (written once by mkpart.py), rebalanced split
    PART = pickle.load(open(sys.argv[4], 'rb')); assert len(PART) == len(ALL)
    todo = [(g, t) for g, t in enumerate(ALL) if PART[g] == wid and t not in done]
else:
    todo = [(g, t) for g, t in enumerate(ALL) if g % W == wid and t not in done]
log = open(f'{LOG}/two_w{wid}.log', 'a')
print('start', wid, W, 'drat', DRAT, 'todo', len(todo), 'done(all)', len(done), flush=True)
nS7 = len(S7); base = {}; basetxt = {}; nvar = {}
enc = EncType.cardnetwrk
for g, (ai, k, c, i) in todo:
    t = time.time()
    cls = encode(ai, k, c, i, enc)
    s = Solver(name='glucose4', bootstrap_with=cls, with_proof=bool(DRAT)); r = s.solve()
    if r:
        m = s.get_model(); gg = np.array([1 if m[e] > 0 else 0 for e in range(N7)])
        msg = f'SAT! {ai} {k} {c} {i} edges {gg.sum()} C4 {c4count(7, gg, S7)} dirs {[int(gg[j*64:(j+1)*64].sum()) for j in range(7)]}'
        print('CRITICAL', msg, flush=True); pickle.dump((ai, k, c, i, gg), open(f'{LOG}/SAT_{ai}_{k}_{c}_{i}.pkl', 'wb'))
        log.write(f'I {g} {ai} {k} {c} {i} res SAT drat - nv 0 ncl {len(cls)} t {time.time()-t:.2f}\n'); log.flush(); s.delete(); continue
    dr = '-'; nv = 0
    if DRAT:
        pr = s.get_proof()
        units = cls[nS7:nS7 + 304]; assert all(len(u) == 1 for u in units)
        rest = cls[:nS7] + cls[nS7 + 304:]
        if k not in base:
            base[k] = rest; basetxt[k] = ''.join(' '.join(map(str, cl)) + ' 0\n' for cl in rest)
            nvar[k] = max(abs(x) for cl in cls for x in cl)
        else:
            assert rest == base[k]
        nv = nvar[k]
        assert max(abs(u[0]) for u in units) <= nv
        cnf = f'{TMP}/w{wid}.cnf'; prf = f'{TMP}/w{wid}.drat'
        with open(cnf, 'w') as f:
            f.write(f'p cnf {nv} {len(cls)}\n'); f.write(basetxt[k]); f.write(''.join(f'{u[0]} 0\n' for u in units))
        with open(prf, 'w') as f: f.write('\n'.join(pr) + '\n')
        o = subprocess.run([DT, cnf, prf, '-t', '5000'], capture_output=True, text=True).stdout
        dr = 'VERIFIED' if any(l.strip() == 's VERIFIED' for l in o.splitlines()) else 'FAILED'
        if dr != 'VERIFIED':
            print('DRAT FAILED', g, ai, k, c, i, o[-2000:], flush=True)
            os.replace(cnf, f'{TMP}/FAILED_{g}.cnf'); os.replace(prf, f'{TMP}/FAILED_{g}.drat')
        else:
            os.remove(cnf); os.remove(prf)
    s.delete()
    log.write(f'I {g} {ai} {k} {c} {i} res UNSAT drat {dr} nv {nv} ncl {len(cls)} t {time.time()-t:.2f}\n'); log.flush()
print('worker done', wid, flush=True)
