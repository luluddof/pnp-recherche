# cross-validate DP vs brute-force checker on random colourings
import random,itertools
from apdp import longest_ap
from check import contains, AP_edges
random.seed(1)
bad=0
for trial in range(300):
    n=random.randint(4,10); p=random.random()
    col={(i,j):(1 if random.random()<p else 0) for i,j in itertools.combinations(range(n),2)}
    L=longest_ap(n,lambda i,j: col[(i,j)]==0)
    for b in range(2,n+1):
        if contains(col,n,AP_edges(b),b,0) != (L>=b): bad+=1
print('mismatches',bad)
