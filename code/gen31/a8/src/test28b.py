import sys; sys.path.insert(0,'.')
exec(open('test28.py').read().split("S=apply_layers(S,[W[5]])")[0])
import ast
lines=open('../w28.txt').read().split('\n')
W7=[(0,8),(1,4),(2,6),(3,9),(5,7),(10,11),(12,13),(14,15),(16,17),(18,24),(19,27),(20,22),(21,25),(23,26)]
L7=[(1,10),(2,13),(4,8),(5,12),(6,9),(7,20),(14,25),(15,22),(17,26),(18,21),(19,23)]
k=int(sys.argv[1])
S=apply_layers(S,[W7,L7][:k]); print('after',5+k,'layers',len(S))
p,c=optimize_window(S,n,iters=1); S2=permute_set(S,p,n)
suf=cegar(n,S2,13-5-k,solver='minisat22',m0=10**6,tlimit=200)
print('RESULT', 'SAT' if isinstance(suf,list) else suf)
