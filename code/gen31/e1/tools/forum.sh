#!/bin/bash
# usage: forum.sh outdir n...
d=$1; shift
for n in "$@"; do [ -s $d/$n.html ] || curl -s -m 30 -o $d/$n.html https://www.erdosproblems.com/forum/thread/$n; sleep 0.4; done
