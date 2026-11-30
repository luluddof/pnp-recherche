import re,html,sys
for f in sys.argv[1:]:
    t=open(f,encoding='utf-8',errors='replace').read()
    t=re.sub(r'<script.*?</script>','',t,flags=re.S)
    t=re.sub(r'<style.*?</style>','',t,flags=re.S)
    t=re.sub(r'<br\s*/?>|</p>|</div>|</li>','\n',t)
    t=re.sub(r'<[^>]+>','',t); t=html.unescape(t)
    t=re.sub(r'[ \t]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
    i=t.find('(The most recent comments are highlighted in a red border.)')
    j=t.find('All comments are the responsibility')
    c=t[i+60:j] if i>=0 else '(no comments section)'
    c='\n'.join(l for l in c.split('\n') if l.strip() not in ('👍','📝','🤖','0','1','2','3'))
    print('=====',f); print(c[:int(__import__('os').environ.get('MAXC','6000'))])
