import sys,pickle; sys.path.insert(0,'.')
exec(open('test28.py').read().split("S=apply_layers(S,[W[5]])")[0])
from greedy import *
st=extend_layer(n,L,S,K=64)
print([len(s) for c,s in st[:10]])
pickle.dump((n,L,st),open('../p28g_6.pkl','wb'))
print('wang L6 size',len(apply_layers(S,[W[5]])))
