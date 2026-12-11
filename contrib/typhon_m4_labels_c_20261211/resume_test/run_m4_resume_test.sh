#!/bin/bash
# Interrupt-and-resume test for the production driver ../m4c_dmrg.py (runs from src/ on Typhon).
# Reference = m4c_dmrg_nockpt_ref.py (the driver before checkpointing was promoted, 2026-12-11).
# Passed before promotion (then testing the identical copy resume_test/m4c_dmrg_ckpt.py): Slurm 17964377, 17964383.
#   inproc : L=32, sectors 0,2, chis 32,64,128.  (1) reference m4c_dmrg_nockpt_ref.py, (2) ../m4c_dmrg.py without --ckpt,
#            (3) ../m4c_dmrg.py with --ckpt, kill -9 once >=1 stage is recorded, then rerun the same command (resume).
#            compare_m4.py checks all three against each other.
#   part1  : L=48, sectors 0,2, chis 64,128,192, --ckpt in ~/cd-conjecture/ckpt/m4labels_20261211/ (meant to be scancel'd)
#   part2  : same command (resumes from part1's checkpoint), then a reference run without --ckpt, then compare.
set -uo pipefail
D=contrib/typhon_m4_labels_c_20261211
T=$D/resume_test
R="${TYPHON_RESULTS:-../results}"; mkdir -p "$R"
CK=$HOME/cd-conjecture/ckpt/m4labels_20261211
mkdir -p "$CK"
echo "threads OMP=${OMP_NUM_THREADS:-} cpus=${SLURM_CPUS_PER_TASK:-} job=${SLURM_JOB_ID:-}"
case $1 in
inproc)
  P="--L 32 --J 0.25 --sectors 0,2 --chis 32,64,128 --bs 8 --max-sweeps 6 --E-tol 1e-8 --mixer-off-after 4"
  python $T/m4c_dmrg_nockpt_ref.py $P --out "$R/orig.json" > "$R/orig.log" 2>&1
  python $D/m4c_dmrg.py $P --out "$R/nockpt.json" > "$R/nockpt.log" 2>&1
  ck=$CK/resumetest_inproc_${SLURM_JOB_ID:-x}_L32.pkl; rm -f "$ck"
  python $D/m4c_dmrg.py $P --ckpt "$ck" --out "$R/killed.json" > "$R/killed.log" 2>&1 &
  pid=$!
  # wait until the first (chi, sector) stage is in --out (checkpoint is written just before), then SIGKILL
  until python -c "import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if sum(len(s['stages']) for s in d['sectors'].values())>=1 else 1)" "$R/killed.json" 2>/dev/null; do
    sleep 0.2; kill -0 $pid 2>/dev/null || break; done
  kill -9 $pid; wait $pid; echo "killed rc=$? at $(date +%T)"
  cp "$R/killed.json" "$R/killed_at_interrupt.json"
  PYTHONPATH=$D python -c "import pickle,sys; c=pickle.load(open(sys.argv[1],'rb')); print('ckpt stages', {z:[r['chi'] for r in v] for z,v in c['stages'].items()})" "$ck"
  python $D/m4c_dmrg.py $P --ckpt "$ck" --out "$R/resumed.json" > "$R/resumed.log" 2>&1
  ls -la "$ck"
  python $T/compare_m4.py "$R/orig.json" "$R/nockpt.json" "$R/resumed.json" --killed "$R/killed_at_interrupt.json" --resumed-log "$R/resumed.log"
  ;;
part1|part2)
  P="--L 48 --J 0.25 --sectors 0,2 --chis 64,128,192 --bs 8 --max-sweeps 6 --E-tol 1e-8 --mixer-off-after 4"
  ck=$CK/resumetest_xjob_L48.pkl
  [[ $1 == part1 ]] && rm -f "$ck" "$ck.tmp"
  python $D/m4c_dmrg.py $P --ckpt "$ck" --out "$R/xjob_$1.json" 2>&1 | tee "$R/xjob_$1.log"
  if [[ $1 == part2 ]]; then
    ls -la "$ck"
    python $T/m4c_dmrg_nockpt_ref.py $P --out "$R/xjob_ref.json" > "$R/xjob_ref.log" 2>&1
    python $T/compare_m4.py "$R/xjob_ref.json" "$R/xjob_part2.json" --resumed-log "$R/xjob_part2.log"
  fi
  ;;
esac
