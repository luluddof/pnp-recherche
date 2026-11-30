# independent check of Theorem 2 strategy: dims p,p^2,p^3 on pairs 12,34,56; X={1,3,5}; every Q in R_max(12|34|56) except 136|245
# has X-flattening bound <= p^5 (target p^6).
from rmax import *
P=parse('12|34|56'); R=rmax(P,6)
for p in [2,3,5]:
    dim=[p,p,p**2,p**2,p**3,p**3]; X={0,2,4}
    bad=[]
    for Q in R:
        b=1
        for K in Q:
            r=1;c=1
            for j in K:
                if j in X: r*=dim[j]
                else: c*=dim[j]
            b*=min(r,c)
        if b>p**5: bad.append((fmt(Q),b))
    print(p,len(R),'target',p**6,'types exceeding p^5:',bad)
