import json, sys, glob, re
seen = set()
for f in sorted(glob.glob(sys.argv[1] + '/*.json')):
    try: d = json.load(open(f))
    except Exception: continue
    if not isinstance(d, list): continue
    for e in d:
        a = 'A%06d' % e['number']
        if a in seen: continue
        seen.add(a)
        lines = [l for l in (e.get('formula', []) + e.get('comment', [])) if re.search('onjectur', l)]
        lines = [l for l in lines if 'Bala' in l or True]
        print(f"{a} [{e['time'][:10]}] {e['name'][:70]}")
        for l in lines: print('    ', l[:300])
