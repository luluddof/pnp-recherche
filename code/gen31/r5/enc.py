# Own SAT encoding (R5), independent of A2's ram.py.
# var x(i,j) TRUE = BLUE (i<j), vertices 0..n-1.
# Red K_a forbidden: every a-subset contains a blue edge.
# Blue AP_b forbidden via inside-out aux vars W[k][(u,v)], u != v, |u-v| >= k:
#   W_k(u,v) is forced TRUE if from v there is a blue nested continuation with k vertices (incl. v),
#   all other vertices strictly between u and v.  W_1 == True (no var).
#   clause: W_k(u,v) or not blue(v,w) or not W_{k-1}(v,w)   for w strictly between u and v.
# Final: not blue(x,y) or not W_{b-1}(x,y) for x<y   (AP_b = x1 + nested continuation of b-1 vertices from y1).
# Soundness: blue AP_b present => chain of forced W's => final clause violated.
# Completeness: no blue AP_b => set W to the true predicate, all clauses hold.
import itertools, sys

def encode(n, a, b, red='K'):
    nv = 0; X = {}
    for i, j in itertools.combinations(range(n), 2):
        nv += 1; X[(i, j)] = nv
    x = lambda i, j: X[(min(i, j), max(i, j))]
    cls = []
    if red == 'K':
        for S in itertools.combinations(range(n), a):
            cls.append([x(u, v) for u, v in itertools.combinations(S, 2)])
    else:
        raise ValueError
    W = {}
    for k in range(2, b):
        W[k] = {}
        for u in range(n):
            for v in range(n):
                if u != v and abs(u - v) >= k:
                    nv += 1; W[k][(u, v)] = nv
    for k in range(2, b):
        for (u, v), var in W[k].items():
            lo, hi = min(u, v), max(u, v)
            for w in range(lo + 1, hi):
                if k == 2:
                    cls.append([var, -x(v, w)])
                elif (v, w) in W[k - 1]:
                    cls.append([var, -x(v, w), -W[k - 1][(v, w)]])
    for xx, yy in itertools.combinations(range(n), 2):
        if b == 2:
            cls.append([-x(xx, yy)])
        elif (xx, yy) in W[b - 1]:
            cls.append([-x(xx, yy), -W[b - 1][(xx, yy)]])
    return nv, cls, X

def write_dimacs(fn, nv, cls):
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (nv, len(cls)))
        for c in cls:
            f.write(' '.join(map(str, c)) + ' 0\n')

if __name__ == '__main__':
    n, a, b = map(int, sys.argv[1:4])
    nv, cls, X = encode(n, a, b)
    fn = 'K%d_AP%d_n%d.cnf' % (a, b, n)
    write_dimacs(fn, nv, cls)
    print(fn, nv, len(cls))
