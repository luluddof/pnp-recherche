# G31-R6b phase 2: write logs/../part3.pkl once: list PART[g] in {0,1,2} for not-yet-done instances (round robin), -1 if done.
import pickle, glob, os
S = '/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b'
OUT = S + '/part3.pkl'
if os.path.exists(OUT): print('part3 exists, kept'); raise SystemExit
ALL = pickle.load(open(S + '/instances.pkl', 'rb')); assert len(ALL) == 40281
done = set()
for fn in glob.glob(S + '/logs/two_w*.log'):
    for l in open(fn):
        if l.startswith('I ') and l.endswith('\n'): done.add(tuple(map(int, l.split()[2:6])))
PART = []; r = 0
for t in ALL:
    if t in done: PART.append(-1)
    else: PART.append(r % 3); r += 1
pickle.dump(PART, open(OUT + '.tmp', 'wb')); os.replace(OUT + '.tmp', OUT)
print('part3 written: done', len(done), 'remaining', r)
