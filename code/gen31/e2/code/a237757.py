# sanity: coefficients of sum_{n>=0} q^{2(n+1)^2}/prod_{k=1}^{2n+1}(1-q^k) vs OEIS A237757 data
import sys, json
N=58
c=[0]*N
n=0
while 2*(n+1)**2 < N:
    # series 1/prod_{k=1}^{2n+1}(1-q^k)
    s=[0]*N; s[0]=1
    for k in range(1,2*n+2):
        for i in range(k,N): s[i]+=s[i-k]
    sh=2*(n+1)**2
    for i in range(N-sh): c[i+sh]+=s[i]
    n+=1
data=[int(x) for x in json.load(open(sys.argv[1]))[0]['data'].split(',')]
print(c[:len(data)]==data[:N] if len(data)>=N else (c[:len(data)]==data, 'offset?'))
print(c[:20]); print(data[:20])
