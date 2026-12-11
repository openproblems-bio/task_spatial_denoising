#!/bin/bash
# DenoIST per task of batch $1: tag (dataset/denoist/variant) | fit failed | removed share. Flags 0% removed with failed fits.
r=$1
for t in ~/bigrun2/$r/results/trace_*.txt; do awk -F'\t' 'NR>1 && $4 ~ /denoist_process/ {print $2, $4}' $t; done | while read h name; do
  tag=$(echo "$name" | sed 's/.*(//; s/)//'); d=$(ls -d ~/runs/$r/work/$h* 2>/dev/null | head -1)
  f=$(grep -ho "fit failed for [0-9]* of [0-9]* cells" $d/.command.log 2>/dev/null | tail -1); m=$(grep -ho "Removed [0-9.]* %" $d/.command.log 2>/dev/null | tail -1)
  flag=""; [[ "$m" == "Removed 0 %" ]] && [[ ! "$f" =~ "failed for 0 of" ]] && flag="  <-- CHECK"
  echo "$tag | $f | $m$flag"
done | sort
