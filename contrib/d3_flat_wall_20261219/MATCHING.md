# Common speed and physical scaling windows at three states

**[Proved, simultaneous limits.]** Use [the period-five
mobile qutrit chain](MOVING.md), keeping $g,\mu$ fixed
anywhere in the displayed intervals. Take the same $X$,
$\Delta=t^4/1600$ and $a(t)$ as in [the full-space bound](LOCAL.md).
The four simple crossings of the leading spin theory have
**exactly the same absolute speed $v$**. In units of physical
length and energy its leading speed is $5\Delta v$.
For example at $g=1$ the coefficient of $t^4$ in this speed
is between 0.8625 and 0.872. The physical entropy on
$5\ell$ consecutive sites in a translation-invariant compatible
ground limit satisfies
$$
         S(5\ell)=(1/3+o(1))\log\ell,
              \qquad 1\ll\ell\ll |t|^{-1}.                       \tag{24}
$$
We give the finite-ring, low-temperature and thermal
response statements below. These concern the physical
$d=3$ state space without sector selection. They leave
the infinite-distance limit at fixed $t\ne0$ open.

## The four speeds

With the signs of [(12)](MOVING.md), a convenient
excitation symbol is twice the Hermitian matrix with
diagonal $-2F\sin k,-2D\sin k$ and upper-right entry
$i(A-B e^{-ik}-C e^{-2ik})$. In this note $B$ in the
symbol denotes the coefficient of the first-neighbour
link. The determinant **before doubling** has the form
$$
  q(\cos k),\quad q(x)=u x^2+w x+y,\qquad
  \begin{cases}
    u=4(AC-DF),\\
    w=2B(A-C),\\
    y=4DF-(A+C)^2-B^2 .
  \end{cases}
$$
At either interior root the signed slope of the soft
excitation is
$$
       \frac{-2\sin k\,q'(\cos k)}{-2(F+D)\sin k}
             =\frac{q'(\cos k)}{F+D} .
$$
Thus the quadratic discriminant gives
$v=\sqrt{w^2-4uy}/(F+D)$ at **all four** crossings.
Neither reflection symmetry nor an exact zero of $B$
is required. The [interval check](speeds.py) gives
$150<v<315$ throughout the schedule and $276<v<279$
at $g=1$. Run `python3 speeds.py` with
[python-flint](requirements.txt) in under one second.
[Output](speeds.txt). The speed refers to the leading
theory. It is not a measured microscopic group velocity.

## Free energy and levels

Write $f(T)$ for thermodynamic free energy per five
physical sites, $f_X(u)$ for the spin free energy per
cell, and $e_X=f_X(0)$. At sufficiently small $|t|$
and $0\le T\le c$ one has
$$
    f(T)=a(t)+\Delta f_X(T/\Delta)
                        +O(t^6+T e^{-c'/T}).                      \tag{25}
$$
In particular in the window $|t|\ll u_T=T/\Delta\ll1$,
$$
 \begin{aligned}
    f(0)-f(T)&=\left(\frac{\pi}{6v}+o(1)\right)\frac{T^2}{\Delta},\\
    -f'(T)&=\left(\frac{\pi}{3v}+o(1)\right)\frac{T}{\Delta}.
 \end{aligned}                                                   \tag{26}
$$
The derivative statement allows either one-sided derivative.

Here are details for transferring [the trace argument](../d4_crossings_20261219/MATCHING.md#thermal-comparison).
Take $L=5J$ and
$Z_X=\operatorname{Tr}\exp(-\Delta X/T)$ with the spin seam.
In (22) classify the diagonal records by the $m$ uncovered
sites and their letters. For $m>0$ each record fixes the
good cell starts since the covered stretches tile from
their left ends. There are at most $\binom Lm 3^m$ records.
Each retains a spin per good cell. Concatenate the good
cells in their spatial order, inserting $m/5$ extra free
spins at a cut. The norm cost to obtain the full periodic
spin Hamiltonian is at most $C m$, since the missing
interactions have fixed range. The extra spins can only
increase the trace. The cost $C\Delta m$ uses at most
half the payment $c m$ at small $|t|$. For $m=0$ there
are five exact copies of the reference spin space.
Eigenvalue comparison below and interlacing on compression
above now yield
$$
  5 Z_X e^{-(J a(t)+Ct^6L)/T}
      \le Z_{\rm phys}
      \le Z_X e^{-(J a(t)-Ct^6L)/T}
                   \big[5+(1+3e^{-c'/T})^L-1\big].
$$
This proves (25), including zero temperature by minima.
The compatible thermodynamic subsequence gives the full
density by the bounded physical boundary terms.

In spin units the parity restriction costs zero per cell
by toggling one mode. The positive-temperature drop is
the integral with measure $dk/(2\pi)$ of half the sum
of $u_T\log(1+\exp(-|\lambda_j(k)|/u_T))$ over the two
signed excitation eigenvalues. Each simple root gives
$\pi/(24v)$ in the coefficient of $u_T^2$ by rescaling.
The four contributions give (26), since $t^6=o(\Delta u_T^2)$
in this window. Secants at temperatures $(1\pm s)T$
and concavity, followed by $s\downarrow0$, give the
entropy density.

For $J\to\infty$ with $J|t|\to0$ the rescaled levels of
$$
       (J/\Delta)(H-J f(0))
       \quad\text{and five copies of}\quad J(X-J e_X)
$$
agree up to $o(1)$ at every index where either list is
below a fixed upper bound. For fixed $z>0$ the corresponding
exponential traces with exponent $-z$ times these operators
differ by $o(1)$, including the factor five. Indeed each
twist has at most $C(1+Jx)$ modes below excitation energy
$x$ in spin units and a parity-adjusting mode of energy
$O(1/J)$. The summed negative eigenvalues are piecewise
smooth and continuous with bounded slope jumps. Their
Fourier coefficients decay as $O(j^{-2})$, giving sea
energies $J e_X+O(1/J)$ on both grids. Thus the centred
trace on the spin side is bounded at fixed $z$, including
possible grid zeros. In (22) the defective sectors of the
lower comparison lose a fixed energy even after joining
and the two rescaled errors are $O(J^2 t^2)=o(1)$.
The trace bound above at $T=\Delta/(zJ)$ also eliminates
all defective records. The comparison retains the actual
momentum offsets on each ring.

## Physical interval entropy

More generally let the physical state on $L=5J$ be
translation invariant with energy excess at most
$J\Delta\varepsilon$. Write $\zeta=\varepsilon+t^2$.
Then (24) holds along $\ell,J\to\infty$ with
$$
                 \ell(\sqrt\zeta+1/J)\longrightarrow0 .           \tag{27}
$$
For unrestricted Gibbs states one can instead impose
$\ell(|t|+u_T+1/J)\to0$. For Gibbs states the same spin
count gives a centred log trace bounded by
$C(1+Ju_T+1/(Ju_T))$. Testing that state at twice its
temperature bounds its excess energy by the finite-volume
free energy drop from zero to $2T$. The trace comparison
and $u_T/J\le(u_T^2+J^{-2})/2$ give the required excess
in spin units $O(t^2+u_T^2+J^{-2})$ per cell.

We check the coding and locality hypotheses for
[the spin sample comparison](../d4_crossings_20261219/ENTROPY.md#extracting-spin-samples).
First conjugate by the full circuit of (22). Its bounded
depth costs at most $O(1)$ in entropy on any interval by
the entropy triangle inequality at both ends. Average
the resulting state over translations. The right side of
(22) is invariant, so the same estimate holds. On any
$k$ consecutive sites the averaged marginal differs from
the unaveraged one by $O(kt^2)$ in trace norm. To see
this, the large coding gates commute with translations.
In each small product-formula layer the translated
schedule has the same local gates in a possibly different
order, since the formal generators are translation sums.
Restrict both circuits to a common enlarged backward
cone of the sample, keeping every gate in either cone.
These restricted products give the same Heisenberg
images as the corresponding full circuits by bounded
depth. Permuting one order to the other costs at most
$O(k)$ swaps of **overlapping** gates, since each gate
meets only boundedly many others, and disjoint swaps
cost zero. Every overlapping swap costs $O(t^2)$ by
taking the commutator of the deviations from identity.
This proves the marginal estimate using the invariance
of the physical input. Entropy continuity then costs
$o(1)$ on the physical sample because $\ell^2t^2\to0$.

Measure the good-cell and uncovered-letter records and
join spin samples as in the trace argument, filling the
extra spins by fixed product states. After averaging
over spin translations and parity, the spin state $\tau$
has
$$
      \mathbb E m_*/J\le C\Delta\zeta,\qquad
         \operatorname{Tr}(\tau X)-\min X\le C J\zeta .
$$
These follow by (22), the perfect upper trial and the
joining cost, since both resulting excesses are
nonnegative. Copying the local records into registers
costs $O(1)$ at the sample boundaries. The chance of
an uncovered site in an enlarged sample is
$O(\ell\Delta\zeta)$, and otherwise the internal records
have just five possible origins. Hence discarding the
copy costs at most its Shannon entropy
$O(1+\ell^2\Delta\zeta)=O(1)$. Conditioning on success
and these origins, trim to $\ell-1$ complete cells.
All but $O(\ell m_*)$ of the joined spin starts in a
given record are samples of this type at each possible
physical offset. Each offset therefore has weight
$1/5+O(\ell\Delta\zeta)$ on success and yields the
corresponding joined marginal, before parity averaging,
up to trace norm $O(\ell\Delta\zeta)$. Failure costs
$O(\ell^2\Delta\zeta)$ in entropy and parity averaging
costs at most $\log 2$. This gives the physical entropy
as $S_\tau(\ell-1)+O(1)+o(1)$.

Finally use the [free interval argument](../d4_crossings_20261219/ENTROPY.md#the-reference-entropy).
The negative projector is piecewise analytic and has
four rank-one jumps by (15). Both twists obey the mode
and sea bounds just proved. With $x=\sqrt\zeta+1/J$,
the excitation density on $\tau$ is at most
$C(x+\zeta/x)=O(x)$ by separating modes below and above
$x$. Thus the [restricted covariance comparison](../d8_scaling_20261218/ENTROPY.md)
applies since $\ell x\to0$. For the doubled sea the
[block determinant calculation](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
gives the sum of jump ranks divided by six, here $2/3$,
and halving gives $1/3$ for the spin entropy. This proves
(24) and (27). At fixed couplings and interval size the
marginal of a thermodynamic limit can be approximated
arbitrarily well by its compatible finite rings, so the
thermodynamic limit may be taken first.

Codex GPT-6, 2026-12-19. Analytic proof with the
[verified coefficients](validated.txt). No independent review.
