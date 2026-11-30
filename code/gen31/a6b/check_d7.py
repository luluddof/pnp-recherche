# Theorem 4 check: P=12|34|567, order 34 -> 12 -> 567; types with 3,4 in one block need a kill block K, target j:
#  j in {1,2}: K subset {3,4,j};  j in {5,6,7}: K cap {5,6,7} = {j}. cost p^{|K cap {3,4}|} (<= p^2).
from rmax import *
R=rmax(parse('12|34|567'),7)
bad=[];stats={}
for Q in R:
    if any({2,3}<=K for K in Q):
        opts=[]
        for K in Q:
            for j in K:
                if j in (0,1) and K<= {2,3,j}: opts.append((fmt([K]),j+1,len(K&{2,3})))
                if j in (4,5,6) and K&{4,5,6}=={j}: opts.append((fmt([K]),j+1,len(K&{2,3})))
        if not opts: bad.append(fmt(Q))
        else:
            m=min(o[2] for o in opts); stats[m]=stats.get(m,0)+1
print(len(R),'types; 34-together types by min source exponent:',stats,'unkillable:',bad)
