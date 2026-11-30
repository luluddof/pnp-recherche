import re,html,sys
for f in sys.argv[1:]:
    t=open(f,encoding='utf-8',errors='replace').read()
    t=re.sub(r'<script.*?</script>','',t,flags=re.S)
    t=re.sub(r'<style.*?</style>','',t,flags=re.S)
    t=re.sub(r'<br\s*/?>|</p>|</div>|</li>','\n',t)
    t=re.sub(r'<[^>]+>','',t); t=html.unescape(t)
    t=re.sub(r'[ \t]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
    i=t.find(' Random\n'); t=t[i+8:] if i>=0 else t
    j=t.find('If you would like to contribute'); 
    if j>=0: t=t[:j]
    k=t.find('Additional thanks')
    print('=====',f); print(t[:int(sys.argv[0] and 6000)])
