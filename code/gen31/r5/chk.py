# R5 independent checker (does not import any A2 code).
# Colouring given as predicate blue(i,j) on vertices 0..n-1 (i != j, symmetric).
import itertools, math
from functools import lru_cache

def longest_ap(n, blue):
    """max #vertices of a blue alternating path x1<x2<..<yq<..<y1 (path x1 y1 x2 y2 ...), starting at the LEFT end.
    H(u,v) = #vertices of a nested continuation starting at v, others strictly between u and v."""
    H = {}
    # process pairs by increasing |u-v|
    for d in range(1, n):
        for lo in range(0, n - d):
            hi = lo + d
            for (u, v) in ((lo, hi), (hi, lo)):
                best = 1
                for w in range(lo + 1, hi):
                    if blue(v, w):
                        h = H[(v, w)] + 1
                        if h > best: best = h
                H[(u, v)] = best
    best = 1 if n else 0
    for x in range(n):
        for y in range(x + 1, n):
            if blue(x, y):
                best = max(best, 1 + H[(x, y)])
    return best

def longest_rap(n, blue):
    # reversed AP = AP in the reversed vertex order
    return longest_ap(n, lambda i, j: blue(n - 1 - i, n - 1 - j))

def has_red_mc(n, red, a):
    nxt = [0] * n
    for v in range(n):
        for w in range(v + 1, n):
            if red(v, w): nxt[v] |= 1 << w
    for s in range(n):
        R = 1 << s
        for k in range(a - 1):
            NR = 0
            for v in range(n):
                if (R >> v) & 1: NR |= nxt[v]
            R = NR
            if not R: break
        if R & nxt[s]: return True
    return False

def red_clique(n, red):
    best = 0
    adj = [set(w for w in range(n) if w != v and red(v, w)) for v in range(n)]
    def rec(cl, cand):
        nonlocal best
        if len(cl) > best: best = len(cl)
        if len(cl) + len(cand) <= best: return
        for v in sorted(cand):
            rec(cl + [v], cand & adj[v] & set(range(v + 1, n)))
    rec([], set(range(n)))
    return best

# brute-force embedding (very naive) for cross-validation on small n
def ap_order(b):
    seq = []; lo, hi = 0, b - 1
    while lo <= hi:
        seq.append(lo)
        if lo != hi: seq.append(hi)
        lo += 1; hi -= 1
    return seq

def bf_has(n, col_ok, edges, k):
    for S in itertools.combinations(range(n), k):
        if all(col_ok(S[u], S[v]) for u, v in edges): return True
    return False

def bf_has_ap(n, blue, b):
    s = ap_order(b); E = list(zip(s, s[1:]))
    return bf_has(n, blue, E, b)

def bf_has_mc(n, red, a):
    E = [(i, i + 1) for i in range(a - 1)] + [(0, a - 1)]
    return bf_has(n, red, E, a)

def word_colouring(w, m):
    blue = lambda i, j: (w[i] - w[j]) % m in (0, 1, m - 1)
    red = lambda i, j: not blue(i, j)
    return blue, red

# ---- constructions as described in A2 notes (re-implemented) ----
def ord_word(a, b):
    m = 2 * a - 1; t = b // 2; eps = 2 if b % 2 else 1
    w = [0, 1] * (t - 1) + [0] * eps
    for k in range(2, 2 * a - 3):
        w += [k] * ((t + eps - 1) if k % 2 == 0 else (t - 1))
    w += [2 * a - 3, 2 * a - 2] * (t - 1)
    return w, m

def ref_word(a, b):
    m = 2 * a - 1; t = b // 2
    if b % 2:
        pre = [[0, 0, 1, 1][i % 4] for i in range(2 * t - 1)]
        L = pre[::-1]; me, mo = t + 1, t - 1
    else:
        L = [1, 0] * (t - 1); me, mo = t, t - 1
    R = [m - 1 - c for c in L][::-1]
    mid = []
    for k in range(2, 2 * a - 3):
        mid += [k] * (me if k % 2 == 0 else mo)
    return L + mid + R, m
