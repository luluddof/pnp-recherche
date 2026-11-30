import sys; from ram import *; from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4])
r,dt,col=solve(n,(rk,a),b)
print(r,valid(col,n,(rk,a),b)); print(show(col,n))
