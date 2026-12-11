#!/bin/bash
cd "$(dirname "$0")"
for N in 12 16 20; do timeout 800 python heis_pr8.py 2 $N; done
for N in 9 12 15; do timeout 800 python heis_pr8.py 3 $N; done
for N in 8 12; do timeout 800 python heis_pr8.py 4 $N; done
for N in 5 10; do timeout 800 python heis_pr8.py 5 $N; done
timeout 800 python heis_pr8.py 6 6
