#!/bin/bash
# usage: drive.sh   -- runs the 64 parts one after another on two threads; finished parts are skipped
cd "$(dirname "$0")"
PARTS=64
for p in $(seq 0 $((PARTS-1))); do
  if [ -f part_$p.out ] && grep -q PASS part_$p.out; then continue; fi
  s=$(date +%s)
  OMP_NUM_THREADS=2 PARTS=$PARTS PART=$p ./verify_r samples_$p.tmp > part_$p.tmp 2> part_$p.err
  rc=$?
  e=$(date +%s)
  echo "elapsed $((e-s)) s, exit code $rc" >> part_$p.tmp
  mv samples_$p.tmp samples_$p.txt
  mv part_$p.tmp part_$p.out
done
