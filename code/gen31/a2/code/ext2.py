import sys
from ext import run; from constr import word3; from check import valid; from ram import show
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); k=int(sys.argv[4]); p=int(sys.argv[5]) if len(sys.argv)>5 else None
w=sys.argv[6] if len(sys.argv)>6 else word3(b)
if p is None: p=len(w)
r,lab,col,n=run(rk,a,b,w,[(p,k)])
print(rk,a,b,lab,r)
if r: print(valid(col,n,(rk,a),b)); print(show(col,n))
