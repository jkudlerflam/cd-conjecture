# Sharper defect and pressure bounds for the two PBP demonstrators

The [parallel derivation](../port_selector_20261218/README.md) and this one
both keep the good interacting paths. Here an exact three-port calculation
raises the two defect costs from .0025 and .005 to .009 and .0115.
Counting individual discarded Hilbert factors also reduces the thermal
prefactor.

## Claim

[proved, computer-assisted] On a ring of $L=3M$ physical sites, $M\ge1$, take
either of the following one-site translation-invariant Hermitian nearest-neighbour
bonds. Use the coefficients in the table, with no extra field or twist.
The notation follows the original [one-flavour](../routeA_demonstrator/cell.py)
and [two-flavour](../routeA_demonstrator_n2/cell2.py) builders. Some of their
function defaults differ from the published examples.

| Physical $d$ | $K,\mu$ | Checks | Port interaction | Interval | $\gamma$ |
|---|---|---|---|---|---|
| 10 | $2,11/20$ | $D_0=D_1=1$, $\kappa=3/5$ | $J_z=-1$, $-2\le J_p\le 2$ | $0\le\lambda\le 3/20$ | $9/1000$ |
| 13 | $3,6/5$ | $D_N=D_C=1$, $D_{02}=4/5$, $\kappa_a=3/5$, $\mathrm{sg}=-1$ | $J_p=J_z=1$ | $0\le\lambda\le 1/5$ | $23/2000$ |

A type word with at least one B is tiled cyclically by runs $BP^k$. Give
each wrong run ($k\ne2$) weight $k+1$, and let $W$ be their total weight.
Set $W=L$ for the all-P word. Write $E_*$ for the **actual** ground energy
in one period-three sector, including the logical interactions. Then every
type sector satisfies

$$
E_{\mathrm{word}}-E_*\ \ge\ \gamma W .
$$

Thus precisely the three translates of PBP minimize the energy among type
sectors. This allows degeneracy within them. A finite number of local
defects can cost only $O(1)$ in total, so a fixed per-site gap to *every*
different pattern would be false.

[proved] If $Z_*$ is the partition function in one such sector, then

$$
3\ \le\ Z_{\rm full}/Z_*\ \le\
3+\big(1+2C_d e^{-\beta\gamma}\big)^L-1.
$$

Here $C_{10}=2^{16/3}$ and $C_{13}=9^{4/3}4^{2/3}$. Consequently the pressure difference per physical site after taking the
thermodynamic limit is at most $T\log(1+2C_d e^{-\gamma/T})$. Both
statements are uniform in the coupling intervals. No Virasoro central
charge follows from selection alone.

## Argument

### Preserve the common interacting paths

Let $b$ be the number of B's. Suppress $-\mu b$ for the moment. A run is
an edge between successive B's with Hamiltonian $R_k$ on its two endpoints
and its P sites. $R_0=K$. Denote by $e_k$ a lower bound for $R_k$. Each
check vanishes on its Bell pair for *any* logical state. At $d=13$ the
pair is entirely on P. At $d=10$ it uses the corresponding partner qubit
in B, with distinct partners for the two incident edges. A fresh $k=2$
edge can therefore be attached at zero **expectation** of $R_2$: use
independent Bell pairs on its two ends. The port marginals are maximally
mixed and every port factor in the interaction is traceless.

Suppose $W>0$ and $b>0$. Keep all $k=2$ edges and drop the other edges,
charging their lower bounds. The retained graph is a union of oriented
paths, possibly with isolated B's. If it needs more than $M$ vertices,
delete a leaf vertex (or an isolated vertex) until it fits. Each deletion
loses at most one further $k=2$ edge. In particular, the number $t$ of
further removed edges satisfies

$$
t\le(b-M)_+
=\left(\sum_{\rm wrong}(2-k)/3\right)_+
\le\sum_{\rm wrong}(2-k)_+/3 .
$$

Keep the joint reduced state on the remaining paths, preserving **all**
their internal energies. At $d=10$ retain only the partner qubits used by
retained edges along with the logical qubits. Arrange the paths in their
forward orientation on $M$ vertices, pad with isolated vertices if needed,
and insert fresh Bell ends to complete the selected ring. Unused logical
qubits may be put in pure states. This construction also works if there
is just one path, or a single vertex and a new self-edge. For one B in
the original ring the only possibilities are the selected $k=2$ word
or $k\ge5$, where the endpoint bounds below apply separately even for
a shared B.

For any state $\rho$ of the word and the constructed selected state
$\rho_*$, taking $R_2\ge-a$ and restoring the chemical terms gives

$$
\langle H\rangle_\rho-\langle H\rangle_{\rho_*}
\ge \sum_{\rm wrong}
\left[e_k+\frac{\mu(k-2)}3-\frac{a(2-k)_+}3\right].
\tag{1}
$$

This compares the two sectors without simultaneous minimization of
adjacent runs. In particular there is no error proportional to the length
of a long correct interval.

### Local certificates

Write $f_R(s)$ for the minimum of $H_R+sV$ on the first checked port
and its neighbouring port, and $f_L(s)$ for the reflected problem with
$H_L$. Here $V$ omits $\lambda$. A half-bond split gives
$R_2\ge f_R(\lambda/2)+f_L(\lambda/2)$. For $k\ge3$ use the two outer
bonds in full and $k-3$ middle bonds. The endpoint operators can overlap
at $k=3$ because these are operator lower bounds.

[certify.py](certify.py) proves the following bounds with exact integers.
All decimals in this table are terminating rationals.

| $d$ | $e_1$ | $f_R(\lambda/2), f_L(\lambda/2)$ | $f_R(\lambda), f_L(\lambda)$ | Additional test |
|---|---:|---:|---:|---|
| 10 | .228 | −.040, −.040 | −.0855, −.0855 | $R_3\ge-.1473$ |
| 13 | .461 | −.052, −.061 | −.174, −.201 | $V_{12}+V_{23}\ge-3.5$ |

Checks are positive at zero coupling by their two-by-two syndrome blocks.
Except for $e_1$, which is independent of $\lambda$, the lower bounds at
the maximum $\lambda$ thus extend by affine interpolation. The $d=10$
endpoints agree by reflection. In its isolated open run or endpoint tests
at $k\ge2$, changing $J_p=2$ to $-2$ is conjugation by $Z$ on alternating
ports, also applying $Z$ to the corresponding partner and logical qubit
at a checked end. Each check then stays fixed. Interpolation gives the full
$J_p$ interval. No such conjugation of an entire interacting ring is needed.

For $d=10$ use $a=.080$. The bracket in (1) is at least
$2-2\mu/3-2a/3$ for $k=0$ and $.228-\mu/3-a/3=.018$ for $k=1$.
For $k=3$ it is at least $\mu/3-.1473$. For $k\ge4$ the port matrix has
minimum at least $-1$ throughout this $J_p$ interval. The bracket is at least

$$
\mu/3-.171+(\mu/3-.15)(k-3).
$$

At $k=4$ this exceeds $5(.009)$ and the slope exceeds $.009$.
The all-P ring costs at least $(\mu/3-.15)L$ above the selected Bell trial.

For $d=13$ use $a=.113$. The first two brackets are at least
$3-.8-2a/3$ and $.461-.4-a/3$. For $k\ge5$, $V\ge-2$ directly from
the diagonal $3\delta_{xz}-1$ and the two exchange blocks. Group
consecutive middle bonds into pairs. Each pair contributes at least
$-.7$, with an unpaired bond contributing at least $-.4$. Thus the bracket
is at least

$$
.025+.1\left\lfloor (k-3)/2\right\rfloor \ \ge\ .0115(k+1).
$$

The short runs $k=3,4$ need a different estimate. For each end $s$
let $G_s(x,y)=H_s+xV_{12}+yV_{23}$, numbering inwards from that end.
The certificate proves four further lower bounds at $\lambda=.2$.

| $(x,y)$ | $G_R$ | $G_L$ | Sum |
|---|---:|---:|---:|
| $(.16,.04)$ | −.169 | −.183 | −.352 |
| $(.20,.10)$ | −.313 | −.326 | −.639 |

For $k=3$ the two operators span the same three ports in reverse order,
so each bond gets $.16+.04$. For $k=4$ the two operators overlap on the
middle bond with weight $.10+.10$. Interpolate from the positive
zero-coupling checks as before. The brackets in (1) are at least
$.4-.352=.048$ and $.8-.639=.161$ respectively, exceeding $4(.0115)$
and $5(.0115)$.

On the all-P ring sum the two-bond inequality over all starting positions
and divide by two. Its energy is at least $-.35L$, versus the trial
$-.4L$. This also handles the endpoint $\lambda=.2$ where the single-bond
estimate alone gives no strict separation.

### Thermal comparison

All additions in the path construction can be pure. By subadditivity the
entropy lost is bounded by the log dimension of the discarded factors.
Let $m$ be the number of wrong runs and $r=(b-M)_+$. Delete exactly
$r$ vertices, counting isolated ones, retaining all others. Thus
$t\le r\le 2m/3$ and $m\le W$. At $d=13$ discard $W-m+2t$ P's and
$r$ B's. Their dimension is at most

$$
9^{W-m+2t}4^r \le (9^{4/3}4^{2/3})^W.
$$

At $d=10$ discard that same number of P's, $r$ logical qubits and
$2(m+t)$ partner qubits (each deleted edge has two ends). This costs

$$
2^{W-m+2t+r+2(m+t)}\le 2^{16W/3}.
$$

For all P the trivial entropy bound $L\log(\dim P)$ suffices. Apply (1) to the sector Gibbs state and use the selected
variational free energy. Each sector contributes at most
$Z_* C_d^{W}e^{-\beta\gamma W}$.

For $W>0$, specify the set of sites in wrong tiles and their B/P values.
Each complementary interval consists of whole BPP tiles and is uniquely
determined. This gives at most $\binom{L}{W}2^W$ choices, including the
all-P word when $W=L$. Summation proves the partition bound. Divide by
$\beta L$ after taking logarithms, take $L\to\infty$ at fixed $\beta$,
then $T\downarrow0$. The period-three pressure per physical site is the
pressure per cell divided by three. Existence follows from bounded
boundary bonds on both finite-alphabet chains.

## How it was established and checked

- Codex (GPT-6), 2026-12-18. Proof, code and numerical comparisons by
  the same model. No independent referee or human review is claimed.
- The exact test builds words directly. Multiply each basis vector by
  $\prod_a \sqrt{r_a}^{\,N_a}$, where $N_a$ counts occupied logical
  registers of flavour $a$, $r_1=2$, $r_2=6$. In each conversion exactly
  one occupation flips, cancelling the square root in the syndrome.
  With this diagonal $S$, the matrix $30000 S(A-bI)S$ has entries in
  $\mathbb Z[\omega]$, $\omega^2+\omega+1=0$. Fraction-free Hermitian
  elimination checks every leading principal minor is a positive integer,
  with zero division remainders. Congruence preserves positivity. The
  largest matrix has dimension 324 and is split by its nonzero graph. The optional floating comparison
  checks every matrix entry against the original builders.
- [Issue #3](https://github.com/jkudlerflam/cd-conjecture/issues/3)
  and the [prior audit](../decisive_attack_20261028/demonstrator/N2_SELECTOR_AUDIT.md)
  identify the lower-bound problem. The repaired numerical table uses
  **both** ends. In fact at $\lambda=.2$ their minima are about
  $-.1731996663$ and $-.2004542629$. For an isolated tail starting at
  $K_0\ge3$, minimize
  $(-\mu+f_R+f_L+(k-3)\lambda v_{\min})/(k+1)$ by taking the smaller
  of its value at $K_0$ and its limit $\lambda v_{\min}$. At zero coupling
  $e_k=0$ exactly for $k\ge2$, witnessed by two independent Bell ends.
  The old positive $e_3,e_4$ are spurious. Their software origin is unknown.

## Reproducing

From here run `python3 -B certify.py` (standard library, about 2 s).
With NumPy and SciPy add `--cross`, which tests all fourteen matrices against
the original implementations. Run `python3 -B check_spectra.py`
to compare every entry of the [run minima and tail table](../routeA_demonstrator_n2/data/selector2.json)
against a separate charge-sector eigensolve (about a minute on the test
machine). It removes idle spectator factors, diagonalizes every remaining
charge block, and checks eigenvectors in the full run space against residuals
and a Bell trial. These numerical checks are separate from the certificates.

## Relation to the rest of the repository

This supplies the sector and pressure comparison requested in
[C47 §8](../../codex/work_C47/PROOF.md) and covers the ten-letter
[weak-XX tuning](../decisive_attack_20261028/demonstrator/README.md)
at the stated $D,\kappa,J_z$. It leaves the gapless logical RG and
identification of $c$ open. The 13-state model here is the frozen
two-flavour demonstrator, distinct from the 13-state mobile construction.
