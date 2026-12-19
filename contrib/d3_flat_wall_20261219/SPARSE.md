# Three sharp maxima for simpler qutrit bonds

**[Computer-assisted proof.]** Restrict the [static qutrit
wall](README.md) to the uniform nearest-neighbour bond
$$
        XY+b P Z+(cY-d Z)P + j PP,\qquad
        P=|W\rangle\langle W|
$$
plus site price $\mu P$, shared equally. As before the
Pauli matrices vanish on W. Use the same all-sector
definition of a [selected gap](LIMIT.md). Each row
gives the largest possible selected gap length and
the largest exact number of free logical qubits per
gap over **all real couplings** in that row. The
displayed fields and price intervals attain both
maxima at fixed finite couplings.

| Class | $b,c,d,j$ | $\mu$ interval | Gap | Qubits |
|---|---|---|---:|---:|
| $c=j=0$ | $.182,0,.595,0$ | $[-.63588,-.63584]$ | 44 | 21 |
| $c=0$, arbitrary $j$ | $.155,0,.517,.1$ | $[-.705025,-.705015]$ | 62 | 30 |
| Arbitrary $c,j$ | $.2687,.0464,.6096,0$ | $[-.5729330,-.5729322]$ | 255 | 126 |

In particular one extra adjacent-wall price increases
the first maximum from 21 to 30. One transverse boundary
field already gives 126 at zero adjacent-wall price.
Adding a second such field permits the [687-qubit
optimum](CAP.md). These are exact degeneracies with
no dynamics. They say nothing about the charge upon
adding wall motion.

The first two bonds each have two reversible pairs,
four diagonal wall-spin entries and one site price.
The second also has one WW diagonal. Their nonzero
coefficient ratios in this expansion are $500/91$
and 10, respectively. The third example has three
reversible pairs, four diagonal bond entries and one
site price. Its ratio is $625/29$. All counts use the
stated Pauli basis and fix the bulk unit. The example
families in the table have two, three and three free
contact coefficients when $j=0$ is fixed in the third,
plus $\mu$. The difference between the two diagonal
spin energies at a given wall side and that difference
in the absence of a wall is invariant under site
gradients, as is the change of the transverse flip
amplitude at the wall. The WW price in this convention
is recoverable by subtracting the two spin-averaged
wall contact energies and adding the spin-averaged
bulk energy, so it also survives gradients and constants.

## Attainment

For $m\ge2$ the [path formula](README.md#the-gap-hamiltonian-and-its-multiplicity)
is valid with $a=0$. At $m=2$ the four strings
$Z_1,X_1Y_2,-Z_2,Y_2$ are independent modulo phases,
giving the same trace test with the first end edge
absent. In particular
$S_2=\sqrt{1+(|b|+|d|)^2}-4/\pi$ for $c=0$.
For $m=1$ the gain before subtracting $2/\pi$ is
$\sqrt{c^2+(b-d)^2}$, and $S_0=-j$.
For the three selected lengths $n$ the positive frequency
counts are respectively 23, 32, 129 from the connected
paths of sizes $n+2,n+2,n+3$. The remaining isolated
vertices contribute no positive frequencies. This gives
the table's logical dimensions.

The [interval script](sparse.py) checks the two price ends
as in [the large certificate](LARGE.md) through gap
300, 350 or 1250, respectively. It tests the tail using
$I_n>1/(3M)$ at that cutoff $M$ and proves uniform
margins per unit displacement and positive slopes exceeding
$10^{-7},10^{-8},10^{-10}$ respectively. The same
wall-free and mixed-layout argument gives a uniform gap
above the selected spaces on all sufficiently long
compatible rings. For (5) the script cancels each
removable common factor $s$ before integration and
uses upper cutoff $42/(2m-3)$ so that the absolute
tail bound integrated from there is at most
$4e^{-42}/(\pi(2m-3))$, including $m=2$.
[Interval output](sparse.txt).

## Global bounds

Run the [same box algorithm](CAP.md) on $A=0$, using
the already proved ceiling 1378. There are five pairs
of parity tests in [the output](sparse_cap.txt).
Every test compares only to strictly shorter lengths,
including length two, or to the candidate shortened by
two. No negative-gain rejection is used here.

1. With $B,C,D$ arbitrary the tests starting at 256
   and 257 give $m\le255$.
2. When also $B=\infty$ the tests at 252 and 253 give
   $m\le251$. This covers $b=0$ with any right field.
3. When $A=C=0$ the tests at 63 and 64 give $m\le62$.
   This includes $d=0$ at arbitrary $c$ for these
   comparisons, because the reflection there equals
   $1/r^2$ and the constant surface term cancels.
4. On that axial face with $D=\infty$ the tests at
   41 and 42 give $m\le40$, also when $B=\infty$
   instead by interchange.
5. On the axial face with $j=0$ the tests at 45 and
   46 give $m\le44$. Here also use the empty gap
   $S_0=0$. Reject if the upper bound on
   $S_m=S_2+I_m-I_2$ is negative. For lower box ends
   $B_0,D_0\ge1$ use the upper field magnitudes
   $1/\sqrt{B_0},1/\sqrt{D_0}$ in $S_2$, and
   $4/\pi>1.27323954473$. For the correction difference
   use its upper bound plus $10^{-9}$ in code units,
   multiplying by $.04413$ at positive sign and $.04412$
   otherwise. With both fields bounded by one, correctly
   rounded square roots and ordinary binary64 operations
   have error below $10^{-12}$ here. Rejection requires
   the result below $-10^{-8}$.

For nonzero $b,c,d$ there are $\lfloor(m+3)/2\rfloor$
positive path frequencies. For nonzero $b,d$ and $c=0$
there are $\lfloor(m+2)/2\rfloor$. The remaining cases
have at least $\lfloor m/2\rfloor$ from the unit path.
Using tests 2–4 when an edge is absent gives the same
upper bounds on logical qubits as in the table even
allowing zero fields.

For $m=2$ in the [uniform quadrature proof](CAP.md#uniform-quadrature-proof)
the strip integral bound becomes
$2\sqrt2\sum_{l\ge1}1/[l(2l-1)]=4\sqrt2\log2<4$.
Use indices $-235$ through 235, replacing the large-node
tail by $\sum 2/s_j$ and using $1-e^{-2t}\ge s/2$ at
the tiny omitted nodes. The same arithmetic proof holds
up to $s=2^{47}$ since every intermediate rational
operation stays in range. Use $E=E_2$ in the error
calculation, which checks the arithmetic sum below
$8\cdot10^{-11}$. Thus the original $10^{-10}$ total
allowance per sum still holds.

Run here with [python-flint](requirements.txt) and the
[C++17 verifier](cap.cpp) as in the full calculation.

```sh
python3 sparse.py
python3 nodes.py --sparse > /tmp/qutrit-sparse.txt
c++ -std=c++17 -O3 -ffp-contract=off -DSPARSE cap.cpp -o /tmp/qutrit-sparse
/tmp/qutrit-sparse < /tmp/qutrit-sparse.txt
```

About three seconds in total locally. Codex GPT-6, 2026-12-19.
No independent review.
