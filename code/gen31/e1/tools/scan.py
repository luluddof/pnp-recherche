import re,html,sys,os,json
D=sys.argv[1]; out={}
for f in sorted(os.listdir(D),key=lambda s:int(s.split('.')[0])):
    n=f.split('.')[0]
    t=open(os.path.join(D,f),encoding='utf-8',errors='replace').read()
    m=re.search(r'last edited (\d\d \w+ \d{4})',t)
    t=re.sub(r'<script.*?</script>','',t,flags=re.S)
    t=re.sub(r'<style.*?</style>','',t,flags=re.S)
    t=re.sub(r'<br\s*/?>|</p>|</div>|</li>','\n',t)
    t=re.sub(r'<[^>]+>','',t); t=html.unescape(t)
    t=re.sub(r'[ \t]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
    i=t.find(' Random\n'); t=t[i+8:] if i>=0 else t
    j=t.find('If you would like to contribute');
    if j>=0: t=t[:j]
    k=t.find('#%s:'%n)
    stmt=t[:k].strip() if k>=0 else t[:800]
    rest=t[k:] if k>=0 else ''
    out[n]={'stmt':stmt,'rest':rest}
json.dump(out,open(sys.argv[2],'w'))
print(len(out))
