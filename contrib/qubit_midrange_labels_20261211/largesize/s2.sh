#!/bin/bash
# stream 2: calibrations + q=3 nu=1/6 J=Js=0.25
export OMP_NUM_THREADS=1
while pgrep -f validate.py >/dev/null; do sleep 5; done
python calib.py 4 128 16 64,128,200
python prod.py 1 128 16,0,0,0 0.25 64,128,200 0
for a in "72 4,4,4" "72 5,4,3" "72 0,6,6" "108 6,6,6" "108 7,6,5" "108 0,9,9" "144 8,8,8" "144 0,12,12"; do
  set -- $a; python prod.py 3 $1 $2 0.25 64,128,256 0
done
python calib.py 3 144 24 64,128,200
