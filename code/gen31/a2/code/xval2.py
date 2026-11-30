import random, itertools
from mcdp import has_red_MC
from check import contains, MC_edges
random.seed(2); bad=0
for tr in range(300):
    n=random.randint(4,10); p=random.random()
    col={(i,j):(1 if random.random()<p else 0) for i,j in itertools.combinations(range(n),2)}
    for a in range(3,n+1):
        if has_red_MC(n,lambda i,j:col[(i,j)]==1,a)!=contains(col,n,MC_edges(a),a,1): bad+=1
print('mismatch',bad)
