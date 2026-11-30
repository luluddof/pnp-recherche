import json, sys, itertools
from check import valid
from apdp import longest_ap
from ram import show
f=sys.argv[1]; rk=sys.argv[2]; a=int(sys.argv[3]); b=int(sys.argv[4])
d=json.load(open(f)); col={tuple(map(int,k.split(','))):v for k,v in d.items()}
n=max(j for i,j in col)+1
assert len(col)==n*(n-1)//2
print(f,'n',n,'checker',valid(col,n,(rk,a),b),'DP longest blue AP',longest_ap(n,lambda i,j:col[(i,j)]==0))
print(show(col,n))
