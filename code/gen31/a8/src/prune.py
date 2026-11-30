# derive smaller network from an n-channel network by fixing top t inputs to -inf and bottom b inputs to +inf.
# Such fixed values never move (top channels always receive min, bottom ones max), so we just delete comparators
# touching them and shift indices. usage: prune.py net.json n t b out.json  (result is re-verified by verify.c)
import json,sys
L=json.load(open(sys.argv[1])); n=int(sys.argv[2]); t=int(sys.argv[3]); b=int(sys.argv[4])
keep=lambda c: t<=c<n-b
net=[[(i-t,j-t) for i,j in lay if keep(i) and keep(j)] for lay in L]
net=[l for l in net if l]
json.dump(net,open(sys.argv[5],'w')); print('n',n-t-b,'depth',len(net),'size',sum(len(l) for l in net))
