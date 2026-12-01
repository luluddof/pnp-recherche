import sys
from r6lib import *
E=set()
for l in open(sys.argv[1]):
    if l.strip():
        u,v=map(int,l.split()); E.add((min(u,v),max(u,v)))
x=np.zeros(448,dtype=np.uint8)
for u,v in E: x[my_eid(7,u,v)]=1
print('edges',x.sum(),'C4',c4count(7,x),'dir counts',[int(x[i*64:(i+1)*64].sum()) for i in range(7)])
