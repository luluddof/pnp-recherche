import sys; from ram import *; from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4])
e=build(n,(rk,a),b)
for i in range(n):
    for j in range(i+1,n):
        if i+1<j and j+1<=n-1 or True:
            if j+1<n:
                p,q=e.X(i,j),e.X(i+1,j+1); e.cls+=[[-p,q],[p,-q]]
with Solver(name='cadical195',bootstrap_with=e.cls) as s:
    r=s.solve(); print(b,n,'toeplitz',r)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        print(valid(col,n,(rk,a),b), 'red distances', [d for d in range(1,n) if col[(0,d)]])
