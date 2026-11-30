import random, math, sys
from chk import *

# 1. validate fast checkers against brute force on random colourings
random.seed(1)
bad = 0
for trial in range(300):
    n = random.randint(5, 11); p = random.choice([0.3, 0.5, 0.7])
    C = {}
    for i in range(n):
        for j in range(i + 1, n): C[(i, j)] = random.random() < p
    blue = lambda i, j: C[(min(i, j), max(i, j))]
    red = lambda i, j: not blue(i, j)
    L = longest_ap(n, blue); LR = longest_rap(n, blue)
    for b in range(2, min(n, 8) + 1):
        if (L >= b) != bf_has_ap(n, blue, b): bad += 1
        # reversed AP brute force: AP in reversed order
        if (LR >= b) != bf_has_ap(n, lambda i, j: blue(n-1-i, n-1-j), b): bad += 1
    for a in range(3, min(n, 6) + 1):
        if has_red_mc(n, red, a) != bf_has_mc(n, red, a): bad += 1
    k = red_clique(n, red)
    if not (bf_has(n, red, list(itertools.combinations(range(k), 2)), k) and
            not bf_has(n, red, list(itertools.combinations(range(k + 1), 2)), k + 1)): bad += 1
print('checker validation mismatches:', bad, flush=True)

# 2. ordered MC family, a<=6, b<=10 ; reflective family a<=6, b<=10
A, B = int(sys.argv[1]), int(sys.argv[2])
fails = 0
for a in range(3, A + 1):
    for b in range(3, B + 1):
        w, m = ord_word(a, b); n = len(w); blue, red = word_colouring(w, m)
        tgt = math.ceil((2 * a - 1) * (b - 1) / 2) - 1
        L = longest_ap(n, blue); mc = has_red_mc(n, red, a); om = red_clique(n, red)
        ok = (n == tgt and L <= b - 1 and not mc and om <= a - 1)
        # tightness info: does it contain blue AP_{b-1}? (just info)
        w2, m2 = ref_word(a, b); n2 = len(w2); bl2, rd2 = word_colouring(w2, m2)
        tgt2 = math.floor((2 * a - 1) * (b - 1) / 2) - 1
        L2 = longest_ap(n2, bl2); LR2 = longest_rap(n2, bl2); mc2 = has_red_mc(n2, rd2, a)
        ok2 = (n2 == tgt2 and L2 <= b - 1 and LR2 <= b - 1 and not mc2)
        print('a=%d b=%d ORD n=%d tgt=%d maxAP=%d redMC=%s redclique=%d %s | REF n=%d tgt=%d AP=%d rAP=%d MC=%s %s'
              % (a, b, n, tgt, L, mc, om, 'OK' if ok else 'FAIL', n2, tgt2, L2, LR2, mc2, 'OK' if ok2 else 'FAIL'), flush=True)
        fails += (not ok) + (not ok2)
print('family failures', fails)
