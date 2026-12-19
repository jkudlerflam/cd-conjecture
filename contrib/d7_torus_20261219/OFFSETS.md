# The zero-mode lattice knows both endpoint Pfaffians

**[Proved, free theorem]** Consider the spin reference of
[the seven-state chain](README.md) with $n$ even, and the
excitation-energy symbol
$$
 h(k)=2i\,\operatorname{diag}
       (e^{ik}T-e^{-ik}T^T+uJ_0,\ uJ_0),
$$
where $J_0$ is the upper shift minus its transpose and $T$
is the real intercell transfer in [the band proof](../d7_majorana_20261218/BAND.md).
Assume $2n$ simple transverse zeros, none at $0,\pi$.
The result applies also to a general finite-range Majorana
symbol in this convention with $2n$ real modes per cell,
$h(-k)=-\overline{h(k)}$, under the same root conditions,
with the spin seam rule below. The energy convention is half
the sum of filled negative energies, plus an optional local
scalar per cell.

List only the **positive angles** $0<k_a<\pi$, $1\le a\le n$.
Let $s_a$ be the sign of the crossing slope, $v_a>0$ its
magnitude, $S=\operatorname{diag}(s_a)$ and
$V_0=\operatorname{diag}(v_a)$. There are $n/2$ slopes of
each sign since the negative rank equals $n$ at both endpoints.
The opposite-angle partner has the same slope. In alpha-then-beta
order define bits $r_0,r_\pi$ by
$$
 (-1)^{r_q}=(-1)^{n/2}\operatorname{sgn}\operatorname{Pf}(h(q)/i),
                         \qquad q=0,\pi .
$$
Set $e_1=(1,0,\ldots,0)^T$ and
$$
 \begin{split}
 \Lambda={}&\{z\in\mathbb Z^n:\sum z_a\equiv0\pmod 2\}\\
 &{}\cup\{z\in(\mathbb Z+\tfrac12)^n:
                   \sum z_a\equiv1+r_0+r_\pi\pmod 2\},\\
 \chi={}&(s_a k_a/(2\pi))_a-r_\pi e_1 .                       \tag{1}
 \end{split}
$$
This is a lattice of covolume one. The first part has covolume
two, and the second is a coset whose double belongs to the
first since $n$ is even. The choice of coordinate for the
last shift has no effect modulo the lattice.

For a positive symmetric $V$ let $u_a$ be the absolute
eigenvalues of $V^{1/2} S V^{1/2}$. Define
$$
 \mathcal B(A,y;V)=
  \frac{\exp(2\pi A\sum_a u_a/24)}
       {\prod_a\prod_{m\ge1}(1-e^{-2\pi A m u_a})}
      \sum_{z\in\Lambda}\exp[-\pi A(z-y)^T V(z-y)] .             \tag{2}
$$
Then for the free **spin** Hamiltonian on $J$ cells with bulk
density $e_0$ per cell,
$$
   \operatorname{Tr}\exp[-A J(H^0_{\rm spin}-J e_0)]
                           =\mathcal B(A,J\chi;V_0)+o(1).        \tag{3}
$$
The error is uniform for $A$ on compact subintervals of
$(0,\infty)$. The formula allows both odd and even $J$.
Dropping the $r_\pi$ shift can exchange the allowed parities
on odd lengths.

## Counting the seas

Use $k=2\pi(m+\nu)/J$, $\nu=0,1/2$, with required spin parity
$-1,+1$ respectively. The seam is minus the spin parity.
For each $0<k<\pi$ the Fourier Majoranas of the pair $k,-k$
supply $2n$ ordinary modes at $k$, with energies the eigenvalues
of $h(k)$. Relative to the even vacuum of onsite
$i\sum_j\alpha_j\beta_j$ the parity change is the change in
the number filled relative to $n$. At self-inverse momenta
it is the sign ratio of Pfaffians given above, since bringing a
real skew form to positive two-mode blocks multiplies both
the product of the Majoranas and the Pfaffian by the determinant
of the orthogonal basis change. The onsite reference has
Pfaffian sign $(-1)^{n(n-1)/2}$. This is the
[spin projection calculation](../small_marker_order_20261219/PACKET.md)
without any additional symmetry relating $k$ to $\pi-k$.

Write $x_a=J k_a/(2\pi)$. In the lowest unrestricted sea choose
$m_a=\lfloor x_a-\nu\rfloor$ as the last mesh index on the
left of the crossing. At an exact equality put that point
in the left part, choosing the corresponding occupation of
the zero mode. In a shifted sea move this edge by any bounded
integer number of steps, continuing to call it $m_a$. Put
$z_a=s_a(m_a+\nu+1/2)$. The negative rank on the positive
mesh starts at $n$ and changes by $-s_a$ after index $m_a$.
Consequently the total number change relative to $n$ per
positive mesh point sums to
$$
        -\sum_a s_a\#\{m>m_a:\ 0<2\pi(m+\nu)/J<\pi\}
                        =\sum_a s_a m_a=\sum_a z_a .             \tag{4}
$$
Here all edges are interior for large $J$ and
$\sum s_a=0$. A displacement of occupied modes at fixed edge
number does not affect this parity. On the antiperiodic mesh
$z$ is integral and the only possible self-inverse point is
$\pi$ for odd $J$, so $\sum z_a\equiv Jr_\pi\bmod2$ is required.
On the periodic mesh $z$ is half integral in every coordinate,
0 is always present and $\pi$ occurs for even $J$.
Thus $\sum z_a\equiv1+r_0+(J+1)r_\pi\bmod2$.
Subtracting $Jr_\pi e_1$ from both $z$ and the signed offset
gives exactly (1).

## Energies and the full trace

For the unshifted unrestricted sea, the Fourier coefficients
of $f(k)=\operatorname{tr}\min(h(k),0)/2$ at nonzero integer
$l$ are
$$
    \widehat f(l)=\sum_{q=\pm k_a}\frac{v_a e^{-ilq}}{4\pi l^2}
                         +O(|l|^{-3})
$$
where the sum includes every $a$. The smooth gapped bands
contribute no derivative jump, and at each simple zero the jump
is $-v_a/2$. Two integrations by parts and bounded variation of
the regular second derivative give the formula. Summing the
Fourier series on the mesh and pairing the two angles gives
$$
 J(E_{\rm sea}-Je_0)=\pi\sum_a v_a
       \left[(m_a+\nu+1/2-x_a)^2-\frac1{12}\right]+O(J^{-1}),
$$
using the Fourier series of $x^2-x+1/6$ on $[0,1]$, obtained
by two integrations by parts. This holds at a mesh zero too.
Increasing $m_a$ by one adds the signed next energy
$2\pi v_a(m_a+1+\nu-x_a)/J+O(J^{-2})$, agreeing with the
difference of squares. The same argument works backwards.
This proves the offset for all bounded shifts. The quadratic
term is precisely $\pi(z-J\chi)^T V_0(z-J\chi)$ after moving
both vectors to the coordinates of (1).

In a fixed small patch of each edge order the levels by
increasing energy. At fixed particle number the displacements
of occupied indices from a consecutive sea, read from the
highest occupied index downwards, are weakly decreasing
nonnegative integers. Conversely every fixed finite partition
is allowed for large $J$. The scaled cost of each box tends to
$2\pi v_a$. Summing the multiplicities of each part size gives
the oscillator product in (2). To justify this passage in the
whole trace, first ignore parity. The centered unrestricted
minimum is bounded in units $1/J$. A flipped level at mesh
distance $d\ge2$ from a crossing costs at least $c d/J$
within a fixed patch and there are boundedly many such levels
per unit of $d$. Outside the patches every flip has a fixed
positive cost. Thus the sum of contributions involving distant
flips is bounded by the corresponding tail of a convergent
product times a bounded sea factor, plus $O(J e^{-c'J})$.
The constants are uniform for the specified aspects. This
proves (3) including exact coincidences.

## Numerical checks

Run `python3 offsets.py` here with NumPy and SciPy,
about two seconds. The [script](offsets.py) takes $n=2$,
$T=I+dJ_0/2$, $u=0.47$, $d=0.31,1.1,-1.1$ to exercise three
endpoint sign patterns. It compares the coset rule and mesh
energies directly to the [literal spin matrices](../d7_scaling_20261218/check.py)
in twelve small sectors. It then compares separate finite
mesh heat products with the two parts of (2) at $A=0.19$.
At $J=1024,1025$ the maximum absolute sector error is below
$1.24\,10^{-4}$. Convergence need not be monotone because the
offsets move. [All errors](offsets.txt).
Codex (GPT-6), 2026-12-19. Analytic proof and numerical
self-checks only.
