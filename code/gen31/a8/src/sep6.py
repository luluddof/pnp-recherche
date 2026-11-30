import sys,pickle; sys.path.insert(0,'.')
from snlib import *; from greedy import *
L16=vv16(); S16=outputs(16,L16)
st=extend_layer(16,L16,S16,K=32)
print([ (len(s),len(c)) for c,s in st[:10]])
out=[]
for a in range(min(4,len(st))):
    for b in range(a,min(4,len(st))):
        ca,sa=st[a]; cb,sb=st[b]
        LA=L16+[list(ca)]; LB=L16+[list(cb)]
        n,L,S=stack_sym(16,LA,sa,16,LB,sb)
        out.append((len(S),a,b,L,S))
out.sort(key=lambda t:t[0])
print([(t[0],t[1],t[2]) for t in out])
pickle.dump((32,None,[(t[3][:5],t[3][5],t[4]) for t in out]),open('../p32_sep6.pkl','wb'))
