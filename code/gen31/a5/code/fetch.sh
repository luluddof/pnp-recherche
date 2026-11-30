#!/bin/bash
# usage: fetch.sh A...  (saves into dl/A.../)
cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a5
for a in "$@"; do mkdir -p dl/$a
 [ -s dl/$a/entry.json ] || curl -s "https://oeis.org/search?q=id:$a&fmt=json" -o dl/$a/entry.json
 curl -s "https://oeis.org/history?seq=$a" -o dl/$a/hist.html; curl -s "https://oeis.org/draft/$a" -o dl/$a/draft.html
 echo "$a: nopending=$(sed 's/<[^>]*>//g' dl/$a/draft.html | grep -c 'No pending') last: $(sed 's/<[^>]*>//g' dl/$a/hist.html | grep -m1 '#[0-9]* by' | tr -s ' ')"
done
