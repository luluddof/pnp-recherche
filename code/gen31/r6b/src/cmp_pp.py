# compare R6b per-B-orbit D x D results with A3b's pp131 logs (cumulative lines every 20 B + final totals per job)
import glob
W0 = '/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31'
A3B = '/home/user/pnp-recherche/code/gen31/a3b/res'
mine = {}
for fn in glob.glob(W0 + '/r6b/logs/pp_DxD_w*.log'):
    for l in open(fn):
        p = l.split()
        if p[0] == 'B':
            b = int(p[1]); assert b not in mine
            mine[b] = dict(pairs=int(p[5]), filt=int(p[7]), hits=int(p[9]), minnu=p[11])
D = [int(t) for t in open(A3B + '/setD.txt').read().split()]
print('B orbits done', len(mine), 'of', len(D), '; all in D:', set(mine) <= set(D))
print('total pairs', sum(v['pairs'] for v in mine.values()), 'filtered', sum(v['filt'] for v in mine.values()),
      'hits', sum(v['hits'] for v in mine.values()), 'min nu (cap 22)', min((int(v['minnu']) for v in mine.values() if v['minnu'] != 'NA'), default=None),
      'B with 0 filtered', sum(v['minnu'] == 'NA' for v in mine.values()))
jobs = [('pp131_DD_a.log', W0 + '/a3b/res/setD_a.txt')] + [(f'pp131_setD_b_0{j}.log', W0 + f'/a3b/res/setD_b_0{j}') for j in range(4)]
ok = 0; bad = 0; incomplete = 0; TP = TF = 0
for log, bs in jobs:
    Bl = [int(t) for t in open(bs).read().split()]
    for l in open(A3B + '/' + log):
        p = l.split()
        if p[0] == 'B':
            j = int(p[1]); pr, fl = int(p[4]), int(p[8])
            sub = Bl[:j + 1]
        elif p[0] == 'done':
            pr, fl = int(p[2]), int(p[4]); sub = Bl; TP += pr; TF += fl
            print(log, 'A3b final pairs', pr, 'filtered', fl, 'hits', p[6])
        else: continue
        if not all(b in mine for b in sub): incomplete += 1; continue
        mp = sum(mine[b]['pairs'] for b in sub); mf = sum(mine[b]['filt'] for b in sub)
        if (mp, mf) == (pr, fl): ok += 1
        else: bad += 1; print('MISMATCH', log, l.strip(), 'mine', mp, mf)
print('A3b D x D totals: pairs', TP, 'filtered', TF)
print('cumulative checkpoints: match', ok, 'mismatch', bad, 'not yet comparable', incomplete)
print('D_a u D_b_0..3 == D:', sorted(sum([[int(t) for t in open(bs).read().split()] for _, bs in jobs], [])) == sorted(D))
