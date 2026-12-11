"""Qubit constants for NOGO.md (pure arithmetic, < 1 s).
Window lemma (qubit form): an effective term on a window meeting a qubits of object x and b of y has
connected OSR <= 4^min(a,b).  Objects at qubit gap g, windows of length <= l: at most l-1-g windows meet
both, each with min(a,b) <= floor((l-g)/2).  SU(n) swap needs n^2-1 <= (l-1-g) 4^floor((l-g)/2).
Order needed at microscopic range R: product projector l <= k(R-1)+1; general classical face
(nogo D1 on the blocked d=2^(R-1) chain) l <= (3k+1)(R-1).
Information bound: two objects jointly stored on |U| qubits with label-independent exterior:
n(n+1)/2 <= 2^|U| (bosonic/any), n(n+1)/2 <= 2^(|U|-1) if both have odd fermion parity.
"""
import math
def lmin(n, g):
    l = g + 2
    while (l - 1 - g) * 4 ** ((l - g) // 2) < n * n - 1: l += 1
    return l
print("n | single-window depth ceil(log4(n^2-1)) | l_min(g=1) | order k (prod. proj.) R=3,4,6,8 | order k (class. face) R=3,4,6,8 | |U|_min any / odd-parity | point-object on-site cap 2^(R-1)>=1+n+n(n-1)/2 needs R>=")
for n in [2, 3, 4, 5, 8, 16, 32, 64, 256, 1024]:
    w = math.ceil(math.log(n * n - 1, 4))
    l = lmin(n, 1)
    kp = [math.ceil((l - 1) / (R - 1)) for R in (3, 4, 6, 8)]
    kf = [max(1, math.ceil((l / (R - 1) - 1) / 3)) for R in (3, 4, 6, 8)]
    U = math.ceil(math.log2(n * (n + 1) / 2)); Uf = math.ceil(math.log2(n * (n + 1)))
    Rp = 1 + math.ceil(math.log2(1 + n + n * (n - 1) // 2))
    print(f"{n:5d} | {w:2d} | {l:3d} | {kp} | {kf} | {U} / {Uf} | {Rp}")
