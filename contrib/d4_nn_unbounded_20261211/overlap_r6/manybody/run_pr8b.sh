#!/bin/bash
cd "$(dirname "$0")"
for U in 0.5 1 2 4; do python pr8.py 2 6 10 3 $U 1; done
for U in 0 1 4 16; do python pr8.py 3 6 10 1 $U; done
for U in 1 4; do python pr8.py 3 6 10 2 $U; done
