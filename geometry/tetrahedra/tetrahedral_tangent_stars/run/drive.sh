#!/bin/bash
# usage: drive.sh worker nworkers   -- runs the parts p with p % nworkers == worker
cd "$(dirname "$0")"
W=$1; NWK=$2; PARTS=64
for p in $(seq 0 $((PARTS-1))); do
  if [ $((p % NWK)) -ne $W ]; then continue; fi
  if [ -f part_$p.out ] && grep -q PASS part_$p.out; then continue; fi
  s=$(date +%s)
  ./tv 108 25 $PARTS $p > part_$p.tmp 2> part_$p.err
  rc=$?
  e=$(date +%s)
  echo "elapsed $((e-s)) s, exit code $rc" >> part_$p.tmp
  mv part_$p.tmp part_$p.out
done
