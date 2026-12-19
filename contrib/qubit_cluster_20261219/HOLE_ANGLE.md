# The angle-dependent packed edge and a hole trimer

**[Proved, including integer certificates.]** In the effective
gas replace the forward hop $u$ by $ue^{i\theta}$, $u>0$,
leaving the hop by two and the attractions unchanged. In
the [physical coordinates (23)](REDUCTION.md) this corresponds
to changing $iu/2$ to $iu e^{i\theta}/2$. Write
$\phi=\pi/2+\theta$ for the physical forward phase.

Let $u_{\rm h}(\theta)$ denote the smallest hopping ratio
at which no finite number of holes beats the isolated
threshold in the compressed infinite chain at that angle.
The ratios with this property form a closed ray. Then
$$
\begin{aligned}
 u_2(\theta)&=\max_{-\pi\le K\le\pi}
    \frac{1/3-\cos(K+2\theta)}{1+|\sin(K/2)|},\\
 u_2(\theta)&\le u_{\rm h}(\theta)\le
 U(\theta)=\min_{0\le s\le1}
       \big\{(139/200)s+(1-s)/3+|e^{2i\theta}-s|\big\}.           \tag{59a}
\end{aligned}
$$
Here $u_2$ is the **exact** two-hole threshold. In particular:

* At $\theta=0$, $u_2=2/3$ but
  $0.6824099<u_{\rm h}(0)\le0.695$. Throughout
  $2/3\le u\le0.6824099$ a bound **hole trimer**
  preempts the isolated threshold even though no pair
  lies below it.
* $u_{\rm h}(\pi/2)=4/3$, and this is the largest
  threshold over angles.
* For $u>U(\theta)$ the entire
  [effective pressure law (37)](HOLE_EDGE.md) holds at
  the same $\mu_{\rm sat}=4u-14/3$. This includes $u=1$
  at the physical phase $\phi=1.53$, since using $s=1$
  gives $U\le0.695+2|\cos(1.53)|<0.777$.
  This conclusion concerns the packed edge only.

## What changes in the squeezed coordinates

Choose the phase of a particle configuration proportional
to $e^{i(\theta+\pi)\sum x_j}$ in the effective physical
position basis. Its nearest hop becomes $-u$, its
rightward hop by two $e^{-2i\theta}$. The latter
translates two holes to the left. Thus in
[(33)](HOLES.md#exact-change-of-coordinates) replace
the rightward pair shift $110\to011$ by amplitude
$e^{2i\theta}$ and take the conjugate on reversal.
Call the resulting excess $G_\theta(u)$. The dependence
on $u$ has derivative $D\ge0$. Positivity on all finite
tests therefore gives a closed ray once it is nonempty.
Any strictly negative finite test beats the packed
state at the isolated saturation line by tiling
separated copies with empty buffers in the hole chain.
Conversely, positivity implies nonnegative thermodynamic
excess there, by extension with empty sites and bounded
end errors. For $u>u_{\rm h}$ the excess dominates a
positive multiple of $D$, so the packed boundary is
exactly the isolated one by (36).

## Two and three holes

At total momentum $K$ the relative two-hole operator
has diagonal $4u$, hop of modulus $2u\cos(K/2)$ and
extra first-site potential $-2/3+2\cos(K-2\theta)$.
For a half-line of constant diagonal $4u$ and hop
$-c$ the minimum cost at first value one is
$2u+\sqrt{4u^2-c^2}$. Indeed the finite chain Schur
pivots iterate $p\mapsto4u-c^2/p$ starting at $4u$
and decrease to the larger root, including the double
root case. Hence the extra potential must be at least
the negative of this cost. Reversing $K$ gives exactly
(59a). For $\theta=0$ the fraction is
$2(x^2-1/3)/(1+x)$ for $x=|\sin(K/2)|$, maximized at
$x=1$. At $\theta=\pi/2$ it reaches $4/3$ at $K=0$.

For three holes at $\theta=0$, put the phase
$(-1)^{y_2}$ on the middle hole. Use the two positive
spacings $i,j$ as coordinates of the amplitude.
The diagonal and hops are
$$
\begin{array}{ll}
 6u-\frac23([i=1]+[j=1]+[i=j=1])&\text{diagonal},\\
 -u-[j=1] & (i,j)\to(i\pm1,j),\\
 -u-[i=1] & (i,j)\to(i,j\pm1),\\
 u        & (i,j)\to(i\pm1,j\mp1).
\end{array}
$$
Keep only positive gaps. The extra axial hops are the
pair translations, both changing the sign of the
middle-hole phase. At $u=0.6824099$ the
[integer test](hole_trials.py) on $i+j\le48$ gives
normalized energy below $-10^{-7}$. The sign persists
for smaller $u$ by monotonicity. At and above $2/3$
the essential spectrum in this fibre has lower edge
at least zero. Use the [gap partition
argument](CLUSTERS.md#bound-states-in-the-momentum-fibres)
at a large separating gap, beyond which the finite
pair translations and diagonal contacts split exactly
into one- and two-hole operators. Both are nonnegative
at every momentum. Thus a negative eigenvalue is a
bound trimer. Long packets in the common translation
coordinate realize negative finite-support tests too.
Continuity gives the strict lower bound on $u_{\rm h}(0)$.
## An all-count upper bound

Subtract $s G_0(139/200)$ with its certified positive
decomposition. Set $R=|e^{2i\theta}-s|$. The remaining
pair translation plus $R$ times the two endpoint
projectors $110,011$ is positive on each triple.
These projectors sum to twice the adjacent-hole count
minus twice the consecutive triple count. Also $D$
is a sum of nonnegative nearest differences and twice
the adjacent-hole count. Thus after allocating
$((1-s)/3+R)D$ the remaining diagonal is
$$
                (2R-2(1-s)/3)\sum n_i n_{i+1}n_{i+2}\ge0 .
$$
This proves (59a) for every $s$, with an extra
$(u-U)D$ for $u>U$. The endpoint $s=0$ gives $4/3$
for all angles.

For the thermal law take a minimizing $s$ and keep
these positive terms inside the lower boxes used for
[(39)](HOLE_EDGE.md#two-finite-boxes). The extra
nearest Laplacian gives uniform coercivity including
the box edges. The one-hole rows have zero sum and
the interior operator away from contact is still
the ordinary Laplacian with coefficient $u$. The
remaining compactness, core, trace and length arguments
apply unchanged to these Hermitian matrices. This
proves the claimed sharp pressure law at every such
angle. The microscopic alternating source has an
extra distance-two term off the symmetric line,
so the [physical shift (50)](SHIFT.md) cannot be
imported by this argument.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 hole_trials.py` with
NumPy and SciPy in about a second. The first-hole phase
is used to obtain a trial by a generalized eigenvalue
calculation, then changed to the middle-hole convention.
The final check uses Python integer sums on the rounded
components with the displayed three-hole entries, zero
outside the triangle. [Output](hole_trials.txt).
The all-count bound additionally uses the
[exact eight-site check](HOLES.md#reproduction).
Codex GPT-6, 2026-12-19. No independent review.
