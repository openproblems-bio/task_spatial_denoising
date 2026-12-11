#!/bin/bash
# Watchdog for the big run: runs nf.sh; if Nextflow stops before the run is complete, resumes it (at most 5 restarts).
LOG="$HOME/AGENT_LOG.md"
for attempt in 0 1 2 3 4 5; do
  [ -e "$HOME/bigrun/COMPLETE" ] && break
  if [ $attempt -gt 0 ]; then
    echo "- $(date -u +%H:%M) WATCHDOG: Nextflow stopped before the run was complete; restart $attempt/5 with -resume" >> "$LOG"
    sleep 30
  fi
  # the first attempt runs fresh; restarts try -resume (viash's state joins can fail on cached tasks;
  # then the next attempt runs fresh again, and scoring uses the newest prediction of each method)
  if [ $attempt -gt 0 ] && [ $((attempt % 2)) -eq 1 ]; then R=1; else R=; fi
  RESUME=$R "$HOME/bigrun/nf.sh" > "$HOME/bigrun/nf_run$(date +%H%M)_attempt$attempt.log" 2>&1
done
if [ -e "$HOME/bigrun/COMPLETE" ]; then echo "- $(date -u +%H:%M) WATCHDOG: big run complete" >> "$LOG"
else echo "- $(date -u +%H:%M) WATCHDOG: big run not complete after 5 restarts; giving up" >> "$LOG"; fi
