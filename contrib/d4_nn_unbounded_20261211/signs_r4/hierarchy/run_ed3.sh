#!/bin/bash
# n = 3 rings (second pass: fewer levels for speed at small J)
cd "$(dirname "$0")"
NEV=4 python ed_tJ.py 3 11 3,3,3 0.001 0.0001
NEV=4 python ed_tJ.py 3 12 3,3,3 1 0.1 0.01 0.001
