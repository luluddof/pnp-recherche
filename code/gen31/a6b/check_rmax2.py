# independent check of Theorem 3': all dims p, X={1,3,5}; list types with bound > p^2; check each has the claimed kill block.
from rmax import *
R=rmax(parse('12|34|56'),6); X={0,2,4}; partner={0:1,1:0,2:3,3:2,4:5,5:4}; pair={0:0,1:0,2:1,3:1,4:2,5:2}
for p in [2,3,7]:
    big=[]
    for Q in R:
        b=1
        for K in Q:
            r=p**len(K&X); c=p**len(K-X); b*=min(r,c)
        if b>p**2:
            # find 2-block {i,j} with pair(i)<pair(j): kill into j with source i, cost p
            kill=[(min(K,key=lambda v:pair[v])+1,max(K,key=lambda v:pair[v])+1) for K in Q if len(K)==2 and pair[min(K)]!=pair[max(K)]]
            big.append((fmt(Q),b,kill))
    print(p,'target',p**3,big)
