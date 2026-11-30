#!/bin/bash
cd "$1"
while read n; do
  [ -s "$n.html" ] || curl -s -m 30 -o "$n.html" "https://www.erdosproblems.com/$n"
  sleep 0.3
done < "$2"
echo done
