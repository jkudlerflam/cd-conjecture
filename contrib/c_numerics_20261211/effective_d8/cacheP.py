"""Compute and cache P(k) on a ring for a member: python3 cacheP.py wallN NRING DPS"""
import sys
import numpy as np
from members import wall
from free import projectors_member
m = wall(int(sys.argv[1][4:])); N = int(sys.argv[2])
np.save(f"data/P_{m['name']}_N{N}.npy", projectors_member(m, N, int(sys.argv[3])))
