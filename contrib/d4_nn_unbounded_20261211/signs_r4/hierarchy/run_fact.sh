#!/bin/bash
cd "$(dirname "$0")"
python factorized.py 2 64 32 64
python factorized.py 2 128 64 96
python factorized.py 2 256 128 128
python factorized.py 3 48 36 128
python factorized.py 3 96 72 192
python factorized.py 3 192 144 256
