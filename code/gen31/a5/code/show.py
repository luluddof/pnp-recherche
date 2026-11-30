import json, sys
for f in sys.argv[1:]:
    d = json.load(open(f))
    if isinstance(d, dict): d = d.get('results', d)
    e = d[0]
    print('A%06d' % e['number'], e['name'], '| offset', e.get('offset'))
    print('  DATA', e['data'][:150])
    for k in ['comment', 'formula']:
        for l in e.get(k, []):
            print('  ', k[0].upper(), l[:400])
    print('=====')
