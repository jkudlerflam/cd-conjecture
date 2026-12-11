#!/bin/bash
# Production queue for task B(ii)/(iii); one thread.  (iii) real-frame iDMRG; (ii) pinned complex iDMRG; controls.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
[ -n "$WAITPID" ] && while kill -0 $WAITPID 2>/dev/null; do sleep 10; done
[ -z "$WAITPID" ] && python3 fourterm.py idmrg 0.1875 1.783 32,48,64,96,128,192,256
python3 fourterm.py idmrg 0.125 1.755 32,48,64,96,128,192,256 0.02
python3 fourterm.py calib xx2 32,48,64,96,128,192,256
python3 fourterm.py calib xxz 32,48,64,96,128,192,256
