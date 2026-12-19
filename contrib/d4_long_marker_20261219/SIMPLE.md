# A period-five interval with coefficient ratio at most 1.109

**[Computer-assisted proof, fixed couplings.]** On
three physical states $A,B,0$, or four states $A,B,0,1$,
write $C$ for the carrier projector onto $A,B$ and
$X$ for their exchange, zero on the data. Write
$P=I-C$. Use the uniform nearest-neighbour Hamiltonian
$$
 H=m N_C+\sum_i\left[
      -|AA\rangle\langle AA|
      -(|AB\rangle\langle BA|+\mathrm{h.c.})
      +P\otimes X-X\otimes P
                  \right]_{i,i+1}.                                \tag{5}
$$
All rings have $L\ge3$ and all sectors enter the comparison.
One may share $m N_C$ equally over incident bonds.
The written expansion uses one diagonal bond monomial,
three or five reversible pairs respectively, and two
equal site projectors. After a common scale there is
one variable $m$ in this family. The cost of a single
isolated carrier relative to a data site is $m$.
The exchange amplitude is one. Both survive constants
and telescoping differences. Their ratio is also the
largest to smallest nonzero coefficient magnitude in
this expansion.

There is a number $1.10825<m_*<1.1085$ such that

* At $m=m_*$ every pattern of length-four runs with
  arbitrary positive gaps of data, including no runs,
  is a ground layout and there are no others. Each
  marker has a unique internal state. The gap is at
  least 0.007.
* At **every** $1.1\le m<m_*$ and $L=5J$, the ground
  layouts are exactly the packed period-five patterns.
  Each run has that same internal state. The ground
  degeneracy is five on qutrits, or $5\cdot2^J$ on
  four states. At $m=11/10$ the coefficient ratio
  is **1.1** and the gap is at least 0.0066.

This special point removes the high scale of the
[general construction](README.md). The markers remain
stationary. The conclusion concerns selection alone.

## Proof

This is (1) at $U=r=1$ and $p=m-1$, after a telescoping
change. The bound (2) is inapplicable. Instead use
$D=C\otimes C-|AA\rangle\langle AA|-
(|AB\rangle\langle BA|+\mathrm{h.c.})\ge0$ and compute
$e_k$ directly for the open run operator
$\sum D_i+X_1-X_k$. Its total cost is
$F_k(m)=1+(m-1)k+e_k$. We have $e_1=0$.

The [integer certificate](simple.py) gives strict lower
bounds on $e_2$ through $e_6$, respectively
$$
             -1.001,\ -1.293,\ -1.434,\ -1.511,\ -1.557 .
$$
There is exactly one level on four carriers below
$-1.433$ and exactly one below $-1$, with no equality
at either threshold. For $k\ge7$ drop all positive
bonds except the two outermost on each end. Each
three-carrier end with its single field has energy
above $-0.86$ by the same certificate. Reflection
and conjugation by $Z^{\otimes3}$ on the carrier
spins interchange these end Hamiltonians. Thus
$e_k>-1.72$ for all $k\ge7$.

Set $m_*=(3-e_4)/4$, so $F_4(m_*)=0$. For
$1.1\le m\le m_*$ write $\beta=-F_4(m)/5\ge0$.
At 1.1, $\beta>0.0066$. Every $k\ne4$ satisfies
$$
                      F_k(m)+(k+1)\beta>0.007 .
$$
For $k\le3$ this follows from $F_k(1.1)$ alone.
For larger $k$ the left side has positive derivative
$(k-4)/5$. At 1.1 its lower bounds at five and six
are $-0.011+6(0.0066)$ and $0.043+7(0.0066)$.
From seven onwards use $1+0.1k-1.72+(k+1)0.0066$.

Add $\beta L$ to every energy and assign each run
one following data letter. The shifted correct-run
cost is zero, every wrong run costs above 0.007 and
any unused data site costs $\beta$. The all-carrier
ring costs at least $(m-1+\beta)L$ since the fields
vanish. The all-data ring costs $\beta L$. The
internal four-run gap exceeds 0.433. This proves
both claims, with a lower bound $\min(0.007,\beta)$
on the gap for $m<m_*$ at compatible lengths.

## Exact check

For each rational threshold $a/b$ with $b>0$ use the
integer matrix $bH_{\rm run}-aI$ in the carrier bit
basis. The [verifier](simple.py) performs fraction-free
symmetric elimination without exchanges. Each elimination
step multiplies the remaining Schur complement by the
current leading principal minor, following from the
two by two determinant identity for a bordered minor.
It checks every division and every nonzero pivot.
The ratios of consecutive leading minors, starting
from the empty minor one, are the diagonal pivots
of ordinary symmetric elimination. Counting their
negative signs gives the number of levels below the
threshold by congruence. No matrix exceeds dimension
64. Run `python3 simple.py` with standard Python in
under a second. [Output](simple.txt).

Codex GPT-6, 2026-12-19. No independent review.
