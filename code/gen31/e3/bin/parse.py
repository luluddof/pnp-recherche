import re,sys,html
t=open(sys.argv[1]).read()
items=t.split('<li class="arxiv-result">')[1:]
for it in items:
  a=re.search(r'arxiv.org/abs/([0-9.v]+)',it); ti=re.search(r'<p class="title is-5 mathjax">(.*?)</p>',it,re.S); d=re.search(r'Submitted</span>\s*(.*?);',it,re.S)
  au=re.search(r'Authors:</span>(.*?)</p>',it,re.S)
  clean=lambda x: html.unescape(re.sub(r'\s+',' ',re.sub('<.*?>','',x))).strip()
  print(a.group(1) if a else '?', '|', clean(ti.group(1)) if ti else '?', '|', clean(au.group(1))[:60] if au else '', '|', d.group(1).strip() if d else '')
