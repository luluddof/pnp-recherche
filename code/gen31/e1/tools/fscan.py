import re,html,sys,os,json
D=sys.argv[1]; pat=re.compile(sys.argv[2],re.I)
for f in sorted(os.listdir(D),key=lambda s:int(re.sub(r'\D','',s) or 0)):
    t=open(os.path.join(D,f),encoding='utf-8',errors='replace').read()
    t=re.sub(r'<script.*?</script>','',t,flags=re.S); t=re.sub(r'<style.*?</style>','',t,flags=re.S)
    t=re.sub(r'<br\s*/?>|</p>|</div>|</li>','\n',t); t=re.sub(r'<[^>]+>','',t); t=html.unescape(t)
    i=t.find('(The most recent comments'); j=t.find('All comments are the responsibility')
    c=t[i:j] if i>=0 else ''
    for m in re.finditer(r'[^.\n]*('+sys.argv[2]+r')[^.\n]*',c,re.I):
        print(f.split('.')[0],'|',re.sub(r'\s+',' ',m.group(0))[:300])
