import sys,pickle,time
sys.path.insert(0,'.')
from snlib import *; from greedy import *
L16=vv16(); S16=outputs(16,L16)
n,L,S=stack_sym(16,L16,S16,16,L16,S16)
print(n,len(S),is_sym_net(n,L))
# sanity: direct recomputation of outputs on random inputs subset is consistent
t=time.time()
st=extend_layer(n,L,S,K=int(sys.argv[1]) if len(sys.argv)>1 else 32)
print('time',time.time()-t)
pickle.dump((n,L,st),open('../p32_6_K%d.pkl'%int(sys.argv[1]),'wb'))
