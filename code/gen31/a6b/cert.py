from exactlb import *
R=[parse(q) for q in '123|456,125|346,134|256,13|2456,14|2356'.split(',')]
import sys
n=int(sys.argv[1])
for k in range(5,n):
    for c in comps(k,5):
        if min(c)>0:
            cert=refute(R,c,n)
            print(n,c,cert)
