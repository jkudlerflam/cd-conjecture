# A period-1029 nearest-neighbour qutrit chain with 512 free qubits per cell

**[Computer-assisted proof at fixed couplings.]** Take one physical
qutrit with states $0,1,W$. Write $P=|W\rangle\langle W|$ and
extend each ordinary Pauli on $0,1$ by zero. Sum the following
Hermitian bond with the same orientation on every edge.
$$
 H=\mu N_W+\sum_j\left[
 X\otimes Y+P\otimes(aX+bZ)+(cY-dZ)\otimes P
 \right]_{j,j+1},
 \qquad (a,b,c,d)=(37,317,21,562)/1000 .                         \tag{1}
$$
Use equal halves for the site cost. For **every**
$\mu\in[-0.57358001,-0.57357998]$ and all sufficiently long
rings $L=1029J$, the exact ground space consists of the
1029 translates of
$$
                (W\,\mathcal K_{1028})^{\otimes J},
             \qquad \dim\mathcal K_{1028}=2^{512}.
$$
Here $\mathcal K_n$ is the specified open $n$-spin ground
space below. There is a positive gap independent of $J$.
Every wall sector is included. In fact varying just $\mu$
selects **each even $n$ from 840 through 1048**, period
$n+1$ with $n/2-2$ independent logical qubits per cell.
These are finite members. This supplies an exact large
space of internal states at a smaller dimension than the
[four-state bound walker](../d4_boundary_20261219/README.md).
The qubits have zero Hamiltonian within that space. Intercell
dynamics and a growing Virasoro charge remain open.

The ordinary matrix-unit expansion has four reversible pairs
(two from $XY$), four diagonal bond entries and one site
price. There are five real parameters before fixing the
endpoint fields, in units of the bulk matrix element.
At the displayed point the ratio of largest to smallest
nonzero magnitudes in this expansion is $1000/21$. For
example the two-spin flip has magnitude one, and the
difference of the single-spin flip amplitudes on replacing
the right neighbour 0 by W is of magnitude $21/1000$.
Both comparisons survive adding constants and telescoping
differences. The price adjustment is much finer than this
coefficient ratio suggests.

## The gap Hamiltonian and its multiplicity

Every $P_j$ commutes with (1). With at least one wall,
decompose into gaps from one W up to the next W, excluding
the latter, and let $m$ be the number of qubit sites in a
gap. Each gap costs $\mu$ plus the spectrum of
$$
      h_m=aX_1+bZ_1+\sum_{j=1}^{m-1}X_j Y_{j+1}
                          +cY_m-dZ_m .                           \tag{2}
$$
Take $h_0=0$ and denote the bottom by $E_m$.

At $m\ge3$ use the Pauli strings in the order
$X_1,Z_1,X_1Y_2,\ldots,X_{m-1}Y_m,-Z_m,Y_m$.
Only consecutive strings anticommute. No nonempty subset
has product proportional to identity. In fact at each
interior site the two incident factors are independent
Paulis, forcing both bonds absent, and the two end pairs
are then independent too. Thus all products have exactly
the same normalized traces as the corresponding products
of $i\gamma_j\gamma_{j+1}$ on a path of $m+4$ Majoranas.
For the latter a nonempty edge set has a nonempty even
set of odd-degree vertices. Its product is traceless by
conjugation with a Majorana from this set. Equality of
all moments identifies the normalized spectral measures.

Let $A_m$ be the real symmetric zero-diagonal path matrix
of size $m+4$ with off-diagonal sequence
$$
                a,b,\ \underbrace{1,\ldots,1}_{m-1},\ d,c .
$$
The Hermitian imaginary hopping matrix of the Majorana
form is conjugate to $A_m$ by diagonal phases. Orthogonal
reduction of its real skew matrix into two-by-two blocks
gives the sum of independent signed positive eigenvalues
of $A_m$. Their signs have equal independent probabilities
by the same trace test. The path has simple spectrum
(the recurrence determines each eigenvector from its first
coordinate), symmetric about zero by sublattice signs.
There are $\lfloor(m+4)/2\rfloor$ positive eigenvalues.
Consequently
$$
 E_m=-\tfrac12\operatorname{Tr}|A_m|,\qquad
 \dim\ker(h_m-E_m)=2^{m-\lfloor(m+4)/2\rfloor} .                  \tag{3}
$$
The spin gap is twice the least positive path eigenvalue.
For even $n$ one can act on the free qubits using just
$Y_j X_{j+1}$ with $2\le j\le n-3$. These commute with
(2), including the boundary fields. Their $n-4$ generators
again anticommute just at neighbours. This even path's
commutation matrix is invertible over the field of two
elements, by the endpoint recurrence. Every nonscalar
monomial therefore has a generator that negates it, so
the monomials are trace orthogonal even on the ground
space. By (3) they span its full matrix algebra.

## Comparing arbitrarily long gaps

Put $S_m=-E_m-2m/\pi$. The following formula separates
a constant $S$ from a decaying correction for $m\ge3$.
For $t>0$, let $r=e^t$, $s=r-r^{-1}$ and set
$$
 R_{a,b}=\frac{s^2+a^2-rsb^2}{r(s^2+a^2)+sb^2},
               \qquad R=R_{a,b}R_{c,d}.                        \tag{4}
$$
Then
$$
 S_m=S+I_m,\qquad
 I_m=\frac1\pi\int_0^\infty 2\cosh t
          \log(1+(-1)^m R\,e^{-2mt})\,dt .                       \tag{5}
$$

To prove this, the elementary integral
$\int_0^\infty\log(1+\lambda^2/s^2)\,ds=\pi|\lambda|$
follows by scaling and integration by parts. Use the paired
eigenvalues in (3), so $-E_m$ is the integral divided by
$\pi$ of $\log(\det(sI+iA_m)/s^{m+4})$. For the path
without its four extra end sites the determinant $U_j$
obeys $U_0=1,U_1=s,U_j=sU_{j-1}+U_{j-2}$ and
$$
          U_j=\frac{r^{j+1}-(-1/r)^{j+1}}{r+r^{-1}} .
$$
Set $f_a=s^2+a^2,g_b=sb^2$ and likewise $f_c,g_d$.
Expanding at the ends gives
$$
 f_a f_c U_m+(g_b f_c+g_d f_a)U_{m-1}+g_b g_d U_{m-2}.
$$
This factors as
$$
 \frac{r^{m+1}(f_a+g_b/r)(f_c+g_d/r)}{r+r^{-1}}
          (1+(-1)^m Rr^{-2m}).
$$
The term proportional to $m$ in the log after normalization
integrates to $2m$, since $\int_0^\infty\log(r/s)\,ds=2$
by integration by parts with $d\log r/ds=1/\sqrt{s^2+4}$.
The remaining constant is $S$, evaluated as $S_4-I_4$.

Each factor in (4) lies between $-r$ and $1/r$.
In particular for $m>5000$ the inequality $\log(1+x)\le x$
gives
$$
 I_m\le\frac{4(m-1)}{\pi(4(m-1)^2-1)}<\frac1{3(m-1)}.            \tag{6}
$$

## Price windows and certificate

For $m=0,1,2$ use $I_m=S_m-S$ directly. The one-site
ground energy is $-\sqrt{a^2+c^2+(b-d)^2}$. For two sites
rotate the two axes incident to the internal bond to Z,
and each transverse field to positive X. This gives
$ZZ+a ZI+b XI+c IZ+d IX$, diagonalized separately.
The [Arb certificate](certificate.py) verifies for every
even $840\le n\le1048$, with $\sigma=2\cdot10^{-11}$,
$$
 \begin{split}
 \kappa_n&=(I_{n+2}-I_{n-2})/4>2\sigma,\quad I_n>1/15000,\\
 I_n-I_m+\kappa_n(m-n)&>2\sigma|m-n|
                 \qquad(0\le m\le5000,\ m\ne n).
 \end{split}                                                     \tag{7}
$$
For larger $m$ this follows from (6). Choose any
$|\kappa-\kappa_n|\le\sigma$ and set
$$
               \mu=S_n-2/\pi-(n+1)\kappa.                              \tag{8}
$$
The allowed half-width is $(n+1)\sigma$. At $n=1028$
the centre is within $2\cdot10^{-12}$ of $-0.573579993847$.
Thus the interval at the start is contained in (8).

Here are details of the integration guarantees. The interval
quadrature uses complex balls with the analytic branch test for
the logarithm. In (5) integrate between $2^{-58}/m$ and
$20/(m-1)$, adding $10^{-15}$ to the resulting ball radius.
Indeed at the lower end $1-e^{-2(m-1)t}\ge(m-1)t$, so the
absolute logarithm is at most $-\log((m-1)t)$ on the omitted
interval. Integration bounds that error by $10^{-16}$.
At the upper end use $|\log(1+x)|\le2|x|$ for $|x|\le1/2$
and integrate $4e^{-(2m-3)t}/\pi$, giving less than
$10^{-16}$. The computation uses enclosing eigenvalues on
the short paths, and cross-checks (5) against several of
these paths. All inequalities in (7) use the balls directly.

## All sectors and uniform gap

Relative to density $-2/\pi-\kappa$, each wall and its
following gap now cost at least
$$
            \mu+E_m+(m+1)(2/\pi+\kappa)
              =\mu+2/\pi-S_m+(m+1)\kappa .
$$

By (7)–(8) this is zero at $n$ and at least
$\sigma |m-n|$ otherwise. Every mixed layout loses,
also if some walls are adjacent. A ring of length
$L=(n+1)J$ with equal gaps $n$ has just $n+1$
possible wall sets. Its gap to excitations within
each wall set follows from (3).

On the wall-free ring use the Jordan–Wigner Majorana
$\gamma_j=Z_1\cdots Z_{j-1}Y_j$. The internal bonds
are $-i\gamma_j\gamma_{j+1}$ and the closing bond
has this form up to a sign in each total parity.
Dropping the parity restriction can only lower
the minimum. The imaginary hopping matrix has
eigenvalues $2\sin(2\pi(k+\alpha)/L)$ up to sign
with $\alpha=0$ or $1/2$. Its negative half trace
norm is bounded below by $-2L/\pi-3/L$ for $L\ge3$.
Indeed summing the geometric series on each half
circle gives the absolute sine sum $2\cot(\pi/L)$
or $2\csc(\pi/L)$ at even $L$, and $\cot(\pi/(2L))$
at odd $L$. Use $\sin x\ge x-x^3/6$ for the
cosecant. Thus for $L\ge500000$ the wall-free
sector exceeds the target by at least
$\sigma L-3/L>\sigma$. Together these comparisons
give the uniform gap and the stated ground space.

## Reproduce

Codex GPT-6, 2026-12-19. No independent review.
Install [python-flint](requirements.txt) and run
`python3 certificate.py` here. It takes about six
seconds locally. [Certified results](certificate.txt).
The numerical search that suggested (1) is unnecessary
for the proof.

As a separate numerical check, run `python3 spin_check.py`
with NumPy in under a second. It compares the complete physical
spin spectra at 3 through 9 sites and evaluates the path at the
example price $\mu=-0.57358$. [Script](spin_check.py) and
[output](spin_check.txt).

The [quadratic-bulk limit](LIMIT.md) proves a uniform
finite ceiling for this static-wall mechanism even with
arbitrary boundary fields and quadratic qubit bulk.

With [just the two diagonal contacts](AXIAL.md), two
reversible pairs suffice for up to 19 certified logical
qubits per cell. The nine-qubit example has coefficient
ratio four.

For a period-five member [allowing the walls to move](MOVING.md)
couples the logical qubits between cells at fourth order.
The resulting leading free theory has $c_L=c_R=1$.

For all the displayed periods, [physical wall order and
momentum copies](ORDER.md) persist at sufficiently weak
fixed hopping.

[The period-1379 example](LARGE.md) raises the certified
count to **687 independent free qubits per cell** with
the same three letters and the same number of bond terms.
It requires finer coupling choices.

[The sharp upper bound](CAP.md) proves optimality of 687
logical qubits under the static-wall, quadratic-bulk
hypotheses, including arbitrary endpoint fields.

[Three smaller sets of terms](SPARSE.md) have sharp
maxima of 21, 30 and 126 logical qubits, respectively.

[Two wall hops alone](EXCHANGE.md) now give four simple
common-speed crossings on two parameter rectangles. The
bulk term stays exactly $XY$. Almost every relative hop
in either rectangle gives independent positive momenta.

For [every rational hop](RATIONAL.md) in those rectangles with
nonzero real part, including $1+2i$, the leading momenta are
independent with $2\pi$. Pure imaginary hops give a relation.
