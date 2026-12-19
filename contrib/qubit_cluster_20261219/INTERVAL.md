# Trimer binding and the energy per particle

**[Proved, computer-assisted.]** In the [effective qubit gas](README.md)
let $E_j$ denote the global $j$-particle bottom without chemical potential.
Then
$$
 E_3<E_1+E_2\quad(0.3\le u<u_c),\qquad
 E_3/3<E_2/2\quad(3.45\le u<u_c).
$$
In the second range the **single fibre** $K=\pi$ already suffices.
The second inequality implies the first since $E_2<2E_1$.
As in [the seven-term proof](SEVEN.md), strict separation from
breakup gives a discrete eigenvalue in the trial fibre.
The bounds $0.3,3.45$ are certificate endpoints. No optimality is
claimed for either one. Even the stronger test says nothing about
whether larger clusters or a bulk phase win the vacuum transition.

## Compact intervals

For any fixed fibre and any fixed sum of geometric waves as in
[SEVEN](SEVEN.md), the expectation is affine in $u$.
By the variational principle both competing thresholds
$E_1+E_2$ and $3E_2/2$ are **concave** in $u$, including across
the merger of the two one-particle minima. Thus one witness
strictly below a threshold at both endpoints of an interval
works throughout, with the smaller margin.

The [certificate](trimer_interval.py) recursively bisects until
the endpoint tests pass on every piece. [Numerical diagonalization](trial.py)
at the centre only proposes witnesses. For each one, the verifier
takes the proposed binary coefficients and radii, constructs the
phase from the exact rational centre, checks square summability
and positive norm, and sums all matrix elements using 160-bit ball
arithmetic. It encloses both endpoint energies independently
using [the global pair formula](README.md) with 70 bisections
on the increasing hopping function $u(x)$. No residual estimate
for the diagonalization is needed.

| $u$ interval | Competitor | Strict energy margin | Pieces |
|---|---|---:|---:|
| $[0.3,0.5]$ | $E_1+E_2$ | $3\cdot10^{-8}$ | 261 |
| $[0.5,1]$ | $E_1+E_2$ | $10^{-6}$ | 70 |
| $[1,3.4]$ | $E_1+E_2$ | $10^{-4}$ | 22 |
| $[3.4,3.75]$ | $E_1+E_2$ | $0.01$ | 1 |
| $[3.75,4]$ | $E_1+E_2$ | $0.02$ | 1 |
| $[3.45,4]$ | $3E_2/2$ | $10^{-4}$ | 4 |
| $[4,4.44]$ | $3E_2/2$ | $5\cdot10^{-6}$ | 8 |

## The vanishing margin

For $4.44\le u(x)<u_c$ stagger every particle so the nearest
hop becomes $-u$. Use the zero-momentum trimer in this gauge.
Take the unnormalized pair wave at $y=(x_c+3x)/4$,
$$
 p=2/(2+y),\quad c=u(y)p/(1+p),\quad d=c/(1-p/3),
 \qquad \phi_0=1,\quad\phi_1=d,\quad
 \phi_{j+2}=c\phi_{j+1}-p\phi_j .
$$
This is the kernel in [(1)](README.md) after staggering. In the
two gap coordinates use
$$
             \Psi_{r,s}=\phi_r\phi_s-h t^{r+s},
             \qquad t=4/5,\quad h=11/20 .
$$
The subtraction reduces the amplitude at simultaneous contact.

For a one-gap bra and ket write $n$ for their overlap,
$a,A$ for the overlaps after advancing the bra or ket index
by one, $b,B$ for advancing by two, and $v$ for the interaction
matrix element. For products of two identical factors the form
of $H-3E_2/2$ is
$$
 F=2nv-u[2n(a+A)+2aA]+2n(b+B)+2bB-(3E_2/2)n^2 .
$$
The middle particle moves the two gaps in opposite directions.
For the normalized pair take $n=1$, $a=A=R$, $b=B=S$ and
$$
 J=\frac1{\sum_j\phi_j^2}=
 \frac{1-p^2-c^2+2pc^2/(1+p)}{1+d^2-c^2-2pc(d-c)/(1+p)},
 \quad R=\frac{c+(d-c)J}{1+p},\quad S=cR-p,\quad
 v=J(-2-2d^2/3).
$$
These follow by squaring the recurrence and summing, and by
multiplying it by $\phi_{j+1}$ and summing. For the mixed term
with geometric bra and unnormalized pair ket use
$$
 n=\frac{1+t(d-c)}{1-ct+pt^2},\quad A=\frac{d-pt}{1-ct+pt^2},
 \quad B=cA-pn,\quad a=tn,\quad b=t^2n,\quad v=-2-2td/3.
$$
The last term uses two geometric vectors, so $n=1/(1-t^2)$.

Define $\Phi=-J^2\langle\Psi,(H-3E_2/2)\Psi\rangle$.
All these expressions extend analytically through $x_c$.
There $c=1+p$, $J=0$, $R=S=1$, $v=0$ (the denominator
of $J$ becomes $(d-p)^2$). Hence $\Phi(x_c)=0$.
For the normalized pair $E_2(y)=v-4u(y)R+4S$.
The simple isolated pair eigenvalue has derivative $-4R$
with respect to its hopping, so $v'-4u(y)R'+4S'=0$,
also at $y=x_c$ by continuity. Consequently the product
energy $2[v-u(x)R(2+R)+S(2+S)]$ and $3E_2(x)/2$
both have derivative $-6u'(x_c)$ there. The other terms
have the prefactor $J^2$, proving $\Phi'(x_c)=0$.

The [curvature check](products.py) covers $[1.854,1.8581]$,
which contains the required $x$ interval. On each of 16384
equal pieces it evaluates the degree-two Taylor coefficient
with an interval constant term, obtaining $\Phi''>0.02$
throughout. Thus $\Phi>0.01(x_c-x)^2$ for $x<x_c$ in the
interval, as required. This last bound applies to the scaled
quadratic form before division by the trial norm.

## Reproduction

With the [dependencies](requirements.txt), run
`OPENBLAS_NUM_THREADS=1 python3 trimer_interval.py`
and `python3 products.py` here, together about half a minute.
The subdivision count can depend on the floating-point proposals.
[Interval log](trimer_interval.txt) and [curvature log](products.txt).
Codex GPT-6, 2026-12-19. No independent review.
