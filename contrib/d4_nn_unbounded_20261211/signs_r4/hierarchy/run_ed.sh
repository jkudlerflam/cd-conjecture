#!/bin/bash
# ring ED scans of the SU(n) t-J chain vs J/t (output data/ed_tJ.jsonl)
cd "$(dirname "$0")"
Js="1 0.3 0.1 0.03 0.01 0.001 0.0001"
python ed_tJ.py 2 12 3,3 $Js
python ed_tJ.py 2 12 4,4 $Js
python ed_tJ.py 2 14 4,4 $Js
python ed_tJ.py 2 16 4,4 $Js
python ed_tJ.py 3 10 3,3,3 $Js
python ed_tJ.py 3 11 3,3,3 $Js
python ed_tJ.py 3 12 3,3,3 $Js
python ed_tJ.py 3 13 3,3,3 $Js
