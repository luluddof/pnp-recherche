import sys,pickle; sys.path.insert(0,'.')
from snlib import *; from greedy import *
pk=sys.argv[1]; nidx=int(sys.argv[2]); K=int(sys.argv[3]); outp=sys.argv[4]; mode=sys.argv[5] if len(sys.argv)>5 else 'size'
n,L,st=pickle.load(open(pk,'rb'))
out=[]
for idx in range(nidx):
    c,S=st[idx]; L6=L+[list(c)]
    sc={'size':None,'maxinv':score_maxinv(n),'suminv':score_suminv(n)}[mode]
    s7=extend_layer(n,L6,S,K=K,score=sc)
    for c7,S7 in s7[:8]: out.append(((sc or len)(S7),idx,L6,c7,S7))
out.sort(key=lambda t:t[0])
print([(t[0],t[1],len(t[3])) for t in out[:16]])
pickle.dump((n,None,[(t[2],t[3],t[4]) for t in out]),open(outp,'wb'))
