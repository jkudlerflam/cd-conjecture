#!/bin/bash
cd "$(dirname "$0")"
Js="1 0.3 0.1 0.03 0.01 0.001 0.0001"
python ed_tJ.py 3 10 3,3,3 $Js
python ed_tJ.py 3 11 3,3,3 $Js
python ed_tJ.py 3 12 3,3,3 $Js
