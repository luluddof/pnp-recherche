import sys,pickle; sys.path.insert(0,'.')
from snlib import *; from enc import *
n,L,st=pickle.load(open('../p28w_6.pkl','rb')); c6,S6=st[0]
n2,_,st7=pickle.load(open('../p28w_7.pkl','rb'))
W7=[(1,10),(2,13),(4,8),(5,12),(6,9),(7,20),(14,25),(15,22),(17,26),(18,21),(19,23)]
def stats(S):
    # number of ones per output vs. "inversions" measure: sum over outputs of number of (1 before 0) pairs
    inv=np.zeros(len(S),dtype=np.int64); ones=np.zeros(len(S),dtype=np.int64)
    for i in range(n):
        b=((S>>U(i))&U(1)).astype(np.int64)
        inv+= (1-b)*ones; ones+=b
    # displacement: for sorted target, count 1s in top part
    disp=np.zeros(len(S),dtype=np.int64)
    pref=np.zeros(len(S),dtype=np.int64)
    for i in range(n):
        b=((S>>U(i))&U(1)).astype(np.int64); pref+=b
    # max inversions
    return len(S), int(inv.sum()), int(inv.max())
print('W7', stats(apply_layers(S6,[W7])))
for L7,c7,S7 in st7[:8]: print('greedy',len(c7),stats(S7))
print('L6 only', stats(S6))
