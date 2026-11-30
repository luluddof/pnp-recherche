import sys,pickle; sys.path.insert(0,'.')
exec(open('test28.py').read().split("S=apply_layers(S,[W[5]])")[0])
L6=W[:5]; L6=[sorted(l) for l in L]
S6=apply_layers(S,[W[5]])
pickle.dump((n,L6,[(tuple(W[5]),S6)]),open('../p28w_6.pkl','wb'))
