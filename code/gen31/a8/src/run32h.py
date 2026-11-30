import sys,pickle; sys.path.insert(0,'.')
from snlib import *; from greedy import *
L16=vv16(); S16=outputs(16,L16)
n,L,S=stack_sym(16,L16,S16,16,L16,S16)
st=extend_layer(n,L,S,K=64,allowed=lambda i,j: (j<16) or (i>=16))
for c,s in st[:6]: print(len(s),len(c),c)
pickle.dump((n,L,st),open('../p32_6h.pkl','wb'))
