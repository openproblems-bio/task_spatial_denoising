#!/bin/bash
# Watchdog for one assignment-2 batch ($RUN): runs nf.sh fresh; restarts (fresh, since -resume fails) at most 2 times.
RUN="${RUN:-bigrun2}"; B="$HOME/bigrun2/$RUN"; LOG="$HOME/AGENT_LOG.md"; mkdir -p "$B"
for attempt in 0 1 2; do
  [ -e "$B/COMPLETE" ] && break
  [ $attempt -gt 0 ] && { echo "- $(date -u +%H:%M) WATCHDOG $RUN: Nextflow stopped early; fresh restart $attempt/2" >> "$LOG"; sleep 30; }
  RUN=$RUN "$HOME/bigrun2/nf.sh" > "$B/nf_run$(date +%H%M)_attempt$attempt.log" 2>&1
done
if [ -e "$B/COMPLETE" ]; then echo "- $(date -u +%H:%M) WATCHDOG $RUN: complete" >> "$LOG"
else echo "- $(date -u +%H:%M) WATCHDOG $RUN: not complete after restarts" >> "$LOG"; fi
