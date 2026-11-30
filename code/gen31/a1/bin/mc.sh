#!/bin/bash
# Monte Carlo certification: 10 exact-Q trials, coordinates uniform in [1,1e9]
for s in 201 202 203 204 205 206 207 208 209 210; do OMP_NUM_THREADS=1 python3 exactq.py 6 2 13 1000000000 $s; done
