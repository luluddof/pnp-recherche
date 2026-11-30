import sys; from ram import *; from check import valid
for (rk,a,b,n) in [('K',3,4,7),('K',3,4,8),('K',4,4,10),('K',4,4,11),('MC',4,4,10),('MC',4,4,11),('MC',5,3,8),('MC',5,3,9)]:
    r,dt,col=solve(n,(rk,a),b)
    print(rk,a,b,n,r,round(dt,2), valid(col,n,(rk,a),b) if r else '')
