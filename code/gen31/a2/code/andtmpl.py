# template search: Andrasfai And(k) blow-up (k=a-1), word = L | middle single runs | R, roles assigned to classes
import itertools, sys
from apdp import longest_ap
a=int(sys.argv[1]); mid=sys.argv[2]   # mid: e.g. "+-+-" sizes t+1 / t-1 pattern for middle runs
k=a-1; m=3*k-1
S={x for x in range(1,m) if x%3==1}
def blue(p,q): return p==q or (q-p)%m in S
def word(roles,t,eps=2):
    p,q=roles[0],roles[1]; u,v=roles[-2],roles[-1]
    w=[p,q]*(t-1)+[p]*eps
    for r,sg in zip(roles[2:-2],mid):
        w+=[r]*((t+eps-1) if sg=='+' else (t-1))
    w+=[u,v]*(t-1)
    return w
def L(w): 
    n=len(w); return longest_ap(n,lambda i,j: blue(w[i],w[j]))
assert len(mid)==m-4
good=[]
for perm in itertools.permutations(range(1,m)):
    roles=(0,)+perm
    if L(word(roles,2))<=4: good.append(roles)
print('a',a,'mid',mid,'t=2 survivors',len(good))
g3=[r for r in good if L(word(r,3))<=6]; print('t=3 survivors',len(g3))
g4=[r for r in g3 if L(word(r,4))<=8]; print('t=4 survivors',len(g4))
for r in g4[:10]: print(r, ''.join('ABCDEFGHIJK'[x] for x in word(r,3)))
