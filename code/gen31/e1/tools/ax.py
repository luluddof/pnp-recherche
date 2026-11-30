import re,html,sys
t=open(sys.argv[1],encoding='utf-8',errors='replace').read()
for blk in t.split('<li class="arxiv-result">')[1:]:
    a=re.search(r'arxiv.org/abs/([\w.\-/]+)',blk); ti=re.search(r'<p class="title is-5 mathjax">(.*?)</p>',blk,re.S)
    su=re.search(r'Submitted</span>\s*(.*?);',blk,re.S)
    f=lambda s: re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>','',s))).strip()
    print(a.group(1) if a else '?','|',f(ti.group(1))[:120] if ti else '?','|',su.group(1).strip() if su else '')
