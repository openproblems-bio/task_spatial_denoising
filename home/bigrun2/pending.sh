#!/bin/bash
# method tasks submitted but not finished in batch $1
r=$1; L=$(ls ~/bigrun2/$r/nf_run*_attempt*.log 2>/dev/null | tail -1); t=$(ls ~/bigrun2/$r/results/trace_*.txt|tail -1)
comm -23 <(grep Submitted $L | sed 's/.*> //' | awk '{print $1}' | sort) <(awk -F'\t' 'NR>1{print $4}' $t | awk '{print $1}' | sort) | sed 's/.*://' | grep -v "mcv\|contrast\|marker\|geometry" | sort | uniq -c
