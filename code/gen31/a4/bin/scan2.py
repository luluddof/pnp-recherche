# descending search for graded constructions: for (r,s) try n from hi down; each run time-limited (subprocess timeout)
import subprocess, sys
r,s,hi,lo,m,tl=map(int,sys.argv[1:7])
n=hi
while n>=lo:
    try:
        out=subprocess.run(['python3','gg_sat.py',str(m),str(r),str(s),str(n),'none',str(tl),'cadical195'],capture_output=True,text=True,timeout=tl).stdout
    except subprocess.TimeoutExpired:
        print((r,s,n),'m',m,'TIMEOUT',flush=True); break
    res=[l for l in out.split('\n') if l.startswith('result') or l.startswith('A ') or l.startswith('verify')]
    print((r,s,n),'m',m,res,flush=True)
    if 'result True' not in out: break
    # jump to achieved size-1
    import re
    k=int(re.search(r'\|A\+B\| (\d+)',out).group(1)); n=min(n,k)-1
