# Selection at nonzero coupling in both port demonstrators

## Claim

[proved, computer-assisted] For the following two Hermitian, one-site
translation-invariant nearest-neighbour bonds on **unrestricted periodic**
chains of length $L=3M$, $M\ge1$, the only ground **type words** are the
three translates of $(BPP)^M$.

* [Ten letters](../routeA_demonstrator/README.md), with $D_0=D_1=1$,
  $\kappa=3/5$, $\mu=11/20$, $K=2$, $J_z=-1$, **any**
  $|J_p|\le2$ and $0\le\lambda\le3/20$.
* [Thirteen letters](../routeA_demonstrator_n2/README.md), with
  $D_N=D_C=1$ except $D_{02}=4/5$, both $\kappa=3/5$, relative
  minus sign, $\mu=6/5$, $K=3$, $J_p=J_z=1$, no logical field,
  phases as in the original bond and $0\le\lambda\le1/5$.

A run consists of one B and the $k$ P's up to the next B. Call the run bad
if $k\ne2$. Let $D$ count the **sites in bad runs**, with $D=L$ for all P.
For a word $w$ write $E_w,Z_w$ for its ground energy and ordinary partition
function, and use $*$ for **one** selected word. Then

$$
 E_w\ge E_*+\gamma D,\qquad
 Z_w(\beta)\le d^{4D}e^{-\beta\gamma D} Z_*(\beta),\qquad
 \gamma_{10}=1/400,\quad \gamma_{13}=1/200.                 \tag{1}
$$

The charge sectors inside a word are unrestricted. The claim allows
additional logical degeneracy. In particular, the low spectra below
$E_*+3\gamma$ are exactly three copies of the selected spectrum in that
window. A single local edit can cost only $O(1)$ in energy, so a fixed
positive **density** gap to every other word is impossible.

## Status and scope

This resolves the dilute-defect and all-length questions in
[issue 3](https://github.com/jkudlerflam/cd-conjecture/issues/3) and
[the ten-letter C47 analysis, §8](../../codex/work_C47/PROOF.md).
It covers the [small transverse hopping option](../decisive_attack_20261028/demonstrator/README.md).
It also transfers any low-temperature pressure coefficient from one
selected word to the full chain. The numerical Virasoro assignments $c=1$
and $c\simeq2$ per vacuum still need their own infrared arguments.
These frozen port models differ from the vacancy and markerless chains.

## Argument

### Local bounds

Write $H_w=-\mu N+\sum R_k$ for $N>0$ B sites. The edge $R_k$ on two
successive B's consists of the two checks and $k-1$ port bonds, with
$R_0=K$. Neighbouring edges can act on the same logical variable. The
checks are positive by their two-by-two syndrome blocks, and each kills
the appropriate Bell state times **any** logical state. In the ten-letter
case its partner lives inside B and is private to the check.
In the thirteen-letter case it lives on P. In either model the $x$ or
$p$ marginal of a fresh Bell state is maximally mixed, so a new $R_2$
with both ports fresh compresses to zero on the entire logical space.

Let $F_s(a)=H_s+aV$ act on one end and one extra active port, $s=L,R$.
The following are strict lower bounds in units of $10^{-3}$, certified at
the largest $\lambda$ and $J_p$ in each claim.

| $d$ | $R_1$ | $F_L(\lambda)$ | $F_R(\lambda)$ | $F_L(\lambda/2)$ | $F_R(\lambda/2)$ |
|---|---:|---:|---:|---:|---:|
| 10 | 228 | −86 | −86 | −30 | −30 |
| 13 | 461 | −201 | −174 | −61 | −52 |

Positivity at zero and affine interpolation give the same bounds
throughout the intervals. At ten letters changing $J_p$ to $-J_p$ in
$F_s$ conjugates the extra port by $Z$, so interpolation works there too.
The [integer certificate](certificate.py) constructs the realification
of each matrix independently, enclosing every radical using integer
square roots and every product by outward rounding. If an entry of
$S A$ is enclosed by $[l_{ij},u_{ij}]$, it suffices to use the lower
matrix $l-\operatorname{diag}_i\sum_j(u_{ij}-l_{ij})$ by
$2|x_i x_j|\le x_i^2+x_j^2$. After subtracting the claimed scalar,
fraction-free elimination checks positive leading minors on every
connected component. The largest real block has order 40.

Splitting the only port bond equally between the two ends gives
$R_2\ge -a$, with $a=0.060,0.113$ respectively. For $k\ge3$ use a
full bond at each end, including when both touch the same middle port.
The other $m=k-3$ bonds satisfy the bounds below.

* At ten letters $V\ge-1$, directly from the diagonal entries $-1$ and
  the block $I+J_p X$.
* At thirteen letters $V\ge-I-\Pi$ where $\Pi$ projects onto the
  two vectors $(|0a\rangle-|a0\rangle)/\sqrt2$, $a=1,2$. Indeed the
  diagonal on $|xy\rangle$ is $3\delta_{xy}-1$ and only $0a,a0$
  exchange. The norm of $\Pi_{12}\Pi_{23}$ is $1/2$. Contracting
  the first pair in one of these vectors times $|b\rangle$ with the
  second pair's antisymmetric bras gives distinct basis outputs of
  amplitude $\pm1/2$, for $b=0,1,2$ and $a=1,2$. Hence
  $\Pi_{12}+\Pi_{23}\le3I/2$ by the two-subspace Gram matrix.
  Group successive middle bonds in pairs, using $V_{12}+V_{23}\ge-7I/2$
  and $V\ge-2I$ for a remainder.

Thus, with decimals exact,

$$
 R_k\ge b_k=\begin{cases}
 -0.172-0.15m & (d=10),\\
 -0.375-0.4m+0.1\lfloor m/2\rfloor & (d=13).
 \end{cases}                                               \tag{2}
$$

On an all-P ring, summing the three-site inequalities cyclically gives
$H\ge-0.35L$ at thirteen letters, and the single-bond bound gives
$H\ge-0.15L$ at ten. The Bell trial has energy $-\mu M$. This already
proves (1) there, using $\dim\mathcal H_w\le d^L$.

### Keeping the good edges

Take a nonselected word with B sites. Regard them as vertices on a
cycle, deleting every bad edge **from the comparison**, while charging
its local lower bound $b_k$ ($b_0=K$ and $b_1$ from the table).
When $N>M$, remove $r=N-M$ consecutive vertices starting immediately
after a bad edge. At most $r$ good edges are lost, since the first
incoming edge was already bad. For $N\le M$ take $r=0$. In either case

$$
 r\le(2N_0+N_1)/3,
$$

where $N_k$ counts runs of length $k$, by $3(N-M)=\sum(2-k)N_k$.
Bound the lost good edges by $-a$ each. Keep the entire operator $G$ on
the surviving good paths, including all shared logical factors.

The surviving vertices fit on the $M$-vertex selected cycle. Concatenate
the paths, including isolated vertices, in order, insert extra vertices
if needed and supply fresh Bell pairs on every missing edge. In ten
letters, omit the unused partner qubits of surviving B's from the
retained space and refresh them as parts of these pairs. Each missing
check uses its own partner. This gives an isometry $W$ from the retained
Hilbert space into the selected sector with

$$
 W^* H_* W=-\mu M+G=:A.
$$

On the competing sector $H_w\ge(A+\delta)\otimes I_{\rm discarded}$
under the corresponding tensor-factor identification, where

$$
 \delta=\sum_{k\ne2}N_k[b_k+\mu(k-2)/3]-ar.
$$

This comparison preserves the energy of arbitrarily long **interacting**
paths exactly. It never assumes simultaneous minimization of adjacent
edges. For $k=0,1$ charge $2a/3,a/3$ respectively against each bracket.
At $k=1$ what remains is at least $0.228-11/60-0.060/3$ or
$0.461-0.4-0.113/3$ respectively. At $k=0$ it exceeds one. For $k\ge3$
the brackets are at least $11/60-0.172+m/30$ or
$0.025+0.1\lfloor m/2\rfloor$. All are at least $\gamma(k+1)$,
including $m=0,1$. Thus $\delta\ge\gamma D$.

Discarded factors are supported on bad runs, the two P's of each lost
good edge, and possibly the terminal B of each bad or lost edge.
The count is at most $D+2r+\sum_{k\ne2}N_k+r\le4D$.
Eigenvalue monotonicity and the min-max principle for the compression
$A$ now give (1), including $\operatorname{Tr}e^{-\beta A}\le Z_*$.

### Pressure and the order of limits

If $D>0$, mark the bad sites and give their binary types. Every unmarked
interval must tile uniquely from its first site by BPP. Hence there are
at most $\binom LD 2^D$ words of that cost, including all P. Summing (1),

$$
 3\le Z_{\rm full}/Z_*\le 2+(1+2d^4 e^{-\beta\gamma})^L .
$$

In the thermodynamic limit at fixed $\beta$ the excess log partition
function per physical site is between zero and
$\log(1+2d^4e^{-\beta\gamma})$. Both limits exist by bounded boundary
terms and subadditivity, using triplets for the selected sector. Taking
$\beta\to\infty$ afterwards leaves the $T^2$ free energy coefficient
unchanged. At fixed length $D$ is a multiple of three, giving the stated
spectral window. Neither conclusion multiplies a per-vacuum charge by three.

## Corrections and reproduction

The old tail at thirteen letters used $2f_R$ and stopped at $k=2999$.
The two endpoints actually have different minima at $\lambda=0.2$,
$f_L\simeq-0.200454263$, $f_R\simeq-0.173199666$ [numerical].
For the simpler unpaired tail starting at $K_0\ge3$ use
$\min(F(K_0),\lambda v_{\min})$, where
$F(k)=(-\mu+f_L+f_R+\lambda v_{\min}(k-3))/(k+1)$ is affine in
$1/(k+1)$. This also corrects the ten-letter diagnostic for parameters
with a decreasing tail. At zero coupling every $k\ge2$ has exact minimum
zero by the two distinct Bell ports. This supersedes the erroneous saved
$k=3,4$ row identified in the [original audit](../decisive_attack_20261028/demonstrator/N2_SELECTOR_AUDIT.md).

From the repository root run

```sh
python3 contrib/port_selector_20261218/certificate.py
python3 contrib/port_selector_20261218/crosscheck.py
(cd contrib/routeA_demonstrator_n2 && python3 selector2.py --out data/selector2.json)
(cd contrib/routeA_demonstrator && python3 selector.py)
```

The first script uses the Python standard library (under one second).
The second takes under one second with NumPy, compares all ten matrices
entrywise with the original physical bonds (maximum error below
$3\cdot10^{-16}$ here) and enumerates all type words through $L=15$
on compatible lengths. The last two numerical diagnostics use NumPy and
SciPy and took about 8 and 2 seconds locally. Neither numerical run spectrum
is an input to the proof.

**Provenance.** Codex (GPT-6), 2026-12-18. Derived the comparison, wrote
and reran the certificates and numerical cross-checks. No independent
human verification is claimed.
