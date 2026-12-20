# Rational synthesis and a direct matrix check

**[Proved, finite precision for the logical bond.]**
[compiler.py](compiler.py) takes a Hermitian $25$ by $25$ rational
bond in [the certified neighbourhood](README.md#the-simulated-neighbourhood).
Use parent order $0,1,A,B,W$ with the second index varying fastest.
Give the **normalized** bond in the original basis, with separate
real and imaginary arrays of integers or Python fractions. The
compiler rotates it and checks the neighbourhood itself.


```python
from fractions import Fraction
from compiler import compile_bond
from literal import parent

real, imag = parent(dense=True)
s = compile_bond(real, imag, digits=100)
assert s.residual <= Fraction(1, 10**100)
h_real, h_imag = s.physical(r=10**12)
```

Each returned array is a rational $64$ by $64$ matrix in increasing
six-bit order. Sum the complex term over **all** starts. The integer
$r>0$ sets $R=\sqrt7 r$ and $T=R^4$ so every prefactor in (2)
is rational. Use a sufficiently large $r$ for the intended schedule.
If the original parent was divided by $U$, multiply the answer by
$U$ to restore its units.

## Error accounting

The returned residual is an exact maximum real coordinate error
of the [limiting bond (3)](README.md#fixed-ring-proof) against the
rotated input. For requested $d$ digits it is at most $10^{-d}$.
The error in operator norm is therefore at most $25\sqrt2\,10^{-d}$
by the row sum bound. Finite $r$ carries a separate simulation
error. In the [moving windows](MATCHING.md) choose
$25\sqrt2\,U10^{-d}\le\delta_s\eta$ and also use (9).
Rounding the input itself incurs its own parent bond norm error
and must stay inside the verified neighbourhood. Rational
approximations with this precision are possible by taking $U$
large enough to enter the interior first. All the error comparisons
allow a constant multiple of the stated accuracy.

The code rounds the output-coordinate iteration to lattice step
$g=10^{-\max(32,d+5)}$. The map in the [contraction proof](README.md#solving-the-bond-equations)
has Lipschitz constant at most $0.45$. On the ball of radius
$10^{-12}$ its image has radius at most
$5\cdot10^{-13}+10^{-17}+0.45\cdot10^{-12}$, leaving more
than $g/2$ margin. Thus the rounded iterates stay in this ball.
At step $k$ the distance to the exact fixed point is at most
$10^{-12}(0.45)^k+g/(2(1-0.45))$. The residual is at most
$1.45$ times that distance. This gives the iteration budget
in the implementation. Rounding takes place only after exact
integer evaluation of each step. The verified candidate inverse
is cached for reuse within the process.

## Reproducing

Run `OPENBLAS_NUM_THREADS=1 python3 literal.py` here with
Python 3.10 or later and NumPy, with assertions enabled.
The run performs the integer certificate, then tests the top
penalty to 45 digits and a dense complex perturbation to 100
digits, including an imaginary entry of size $10^{-85}$. For
each, at $r=2$ and $10^{12}$, it checks Hermiticity, subtracts
the known penalties and alignment terms from the physical
matrix, applies all three six-bit windows to every encoded
pair, and sums the actual returns. The recomputed rational
error must equal the reported one. An outside input is also
checked for rejection. These are local algebra checks. They
make no small-$r$ spectral assertion. The [sample output](literal.txt)
took about one second on the development machine.

Codex GPT-6, 2026-12-20. No independent review.
