# Compare the enumeration of two_drat.py (dry_enum.pkl) with A3b's logs:
#  - per (ai,k,c) cand counts in a3b res/two_run_*.out (ai>=2; ai 0,1 have no per-(k,c) log)
#  - per-ai instance counts in res/two_main.log and res/count_two.pkl (with ordering)
import sys,pickle,glob,re
O=sys.argv[1]; RES='/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3b/res'
rows,per_ai,nbad=pickle.load(open(O+'/dry_enum.pkl','rb'))
mine={(a,k,c):n for a,k,c,n in rows}
tot=sum(per_ai.values()); print('total',tot,'bad',nbad,'ais',len(per_ai))
logkc={}; bad=0
for fn in glob.glob(RES+'/two_run_*.out'):
    for l in open(fn):
        m=re.match(r'ai (\d+) k (\d+) c (\d+) cands (\d+) ',l)
        if m:
            key=tuple(int(t) for t in m.groups()[:3]); n=int(m.group(4))
            if key in logkc and logkc[key]!=n: print('INCONSISTENT LOG',key); bad+=1
            logkc[key]=n
cmp=0
for key,n in logkc.items():
    cmp+=1
    if mine.get(key)!=n: print('MISMATCH (k,c)',key,n,mine.get(key)); bad+=1
print('per-(ai,k,c) compared',cmp,'of',len(mine),'; ais covered',len({k[0] for k in logkc}))
logai={}
for l in open(RES+'/two_main.log'):
    t=l.split()
    if len(t)>2 and t[1]=='inst': logai[int(t[0])]=int(t[2])
for a,n in logai.items():
    if per_ai[a]!=n: print('MISMATCH two_main.log ai',a,n,per_ai[a]); bad+=1
print('two_main.log ais',len(logai),'sum',sum(logai.values()))
ct=pickle.load(open(RES+'/count_two.pkl','rb'))
for a,s_,so in ct:
    if per_ai[a]!=so: print('MISMATCH count_two ai',a,so,per_ai[a]); bad+=1
print('count_two sum',sum(x[2] for x in ct))
print('MISMATCHES',bad)
