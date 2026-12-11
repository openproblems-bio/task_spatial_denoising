#!/bin/bash
# exit 0 when batch $1 has all its method tasks (27 per dataset) in its traces
r=$1; n=$(grep -c '  - id:' ~/runs/$r/temp/test_benchmark/params.yaml)
d=$(cat ~/bigrun2/$r/results/trace_*.txt | awk -F'\t' '$4 ~ /_process/ && $4 !~ /mcv|contrast|marker|geometry/' | wc -l)
echo "$r $d / $((n*27))"; [ $d -ge $((n*27)) ]
