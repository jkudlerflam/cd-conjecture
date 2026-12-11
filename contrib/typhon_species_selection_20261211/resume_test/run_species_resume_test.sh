#!/bin/bash
# Interrupt-and-resume test of pr8_big.py / run.sh resume (runs from src/ on Typhon).
#   inproc : reference = run.sh on a size list in ref/; then run.sh on the same list in int/, kill -9 once the
#            first size is complete and the second size has >=2 contents, rerun run.sh in int/ (resume), compare.
#            Also: torn last line (simulated partial write) -> does resume survive?
#   part1  : run.sh 4:12,4:13 into $TYPHON_RESULTS (meant to be scancel'd)
#   part2 PART1_RESULTS : copy part1's energies files into $TYPHON_RESULTS, rerun run.sh (resume), then a fresh
#            reference into ref/, compare.
set -uo pipefail
D=contrib/typhon_species_selection_20261211
T=$D/resume_test
R="${TYPHON_RESULTS:-../results}"; mkdir -p "$R"
echo "cpus=${SLURM_CPUS_PER_TASK:-} job=${SLURM_JOB_ID:-}"
case $1 in
inproc)
  S=3:12,4:10,3:13
  mkdir -p "$R/ref" "$R/int"
  TYPHON_RESULTS="$R/ref" bash $D/run.sh $S > "$R/ref.log" 2>&1; echo "ref rc=$?"
  TYPHON_RESULTS="$R/int" bash $D/run.sh $S > "$R/int_killed.log" 2>&1 &
  pid=$!
  until [[ -f $R/int/energies_n4_N10.jsonl ]] && (( $(wc -l < "$R/int/energies_n4_N10.jsonl") >= 2 )); do
    sleep 0.1; kill -0 $pid 2>/dev/null || break; done
  pkill -9 -P $pid; kill -9 $pid; wait $pid 2>/dev/null; echo "killed at $(date +%T)"
  wc -l "$R"/int/*.jsonl; cp -r "$R/int" "$R/int_at_interrupt"
  TYPHON_RESULTS="$R/int" bash $D/run.sh $S > "$R/int_resumed.log" 2>&1; echo "resume rc=$?"
  python $T/compare_species.py "$R/ref" "$R/int" --resumed-log "$R/int_resumed.log" --at-interrupt "$R/int_at_interrupt"
  # torn write: drop the last full line of a finished file and append half of it, as a kill mid-write would leave
  mkdir -p "$R/torn"; cp "$R/ref/energies_n3_N13.jsonl" "$R/torn/"
  f=$R/torn/energies_n3_N13.jsonl; last=$(tail -n 1 "$f"); head -n -1 "$f" > "$f.x"; printf '%s' "${last:0:40}" >> "$f.x"; mv "$f.x" "$f"
  python $D/pr8_big.py energies --n 3 --N 13 --out "$f" > "$R/torn.log" 2>&1; echo "torn-line resume rc=$?"; tail -n 3 "$R/torn.log"
  ;;
part1)
  bash $D/run.sh 4:12,4:13
  ;;
part2)
  cp -v "$2"/energies_*.jsonl "$R/"; wc -l "$R"/energies_*.jsonl
  bash $D/run.sh 4:12,4:13 > "$R/resumed.log" 2>&1; echo "resume rc=$?"
  mkdir -p "$R/ref"; TYPHON_RESULTS="$R/ref" bash $D/run.sh 4:12,4:13 > "$R/ref.log" 2>&1; echo "ref rc=$?"
  python $T/compare_species.py "$R/ref" "$R" --resumed-log "$R/resumed.log" --at-interrupt "$2"
  ;;
esac
