from math import comb
def circ(r,s):
    # Hopf-Stiefel: smallest n with C(n,k) even for n-r<k<s
    n=max(r,s)
    while True:
        if all(comb(n,k)%2==0 for k in range(n-r+1,s)): return n
        n+=1
for r in range(9,13):
    print(r,[ (s,circ(r,s)) for s in range(r,21)])
