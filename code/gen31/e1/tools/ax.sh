#!/bin/bash
# ax.sh name "query words"
D=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/e1
q=$(python3 -I -c "import urllib.parse,sys;print(urllib.parse.quote_plus(sys.argv[1]))" "$2")
curl -s -m 40 -o $D/dl/arx/$1.html "https://arxiv.org/search/?query=$q&searchtype=all&order=-announced_date_first&size=25"
python3 -I $D/tools/ax.py $D/dl/arx/$1.html | head -${3:-12}
