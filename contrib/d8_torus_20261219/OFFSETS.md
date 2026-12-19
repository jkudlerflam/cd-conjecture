# Occupied background and the zero-mode lattice

## Free result

**[Proved.]** In the free reference of [the discrete action](README.md)
or any finite-band Hermitian analytic one-dimensional Bloch
symbol $h(k)$ with $2F\ge2$ simple Fermi crossings, choose
a cut $k_c$ away from the roots. Work in a lift
$(k_c,k_c+2\pi)$, taking $k_c=-\pi$ when possible. Put
$$
 r=\operatorname{rank}1_{\{h(k_c)<0\}},\qquad
 s_a=\operatorname{sign}E'_a(k_a),\quad u_a=|E'_a(k_a)|,\qquad
 y_a=J\left(r\,1_{a=1}+\frac{s_a k_a}{2\pi}\right).
$$
The $k_a$ are in this lift, $E_a$ the locally crossing
eigenvalue, $J$ the number of cells. There are $F$ slopes
of either sign. Use the lattice
$$
 \Lambda=\{z\in\mathbb Z^{2F}:\ \sum z_a\in2\mathbb Z\}
 \ \cup\
 \{z\in(\mathbb Z+1/2)^{2F}:\ \sum z_a\in2\mathbb Z+1\}.
$$
Let $Z^0(\alpha)$ be the free spin trace with the parity rule
of (1) there, including $e^{2i\alpha N_{\rm bits}}$.
For $x=Ns/J$ in compact subsets of $(0,\infty)$ and
$e_f=(2\pi)^{-1}\int\operatorname{tr}\min(h(k),0)\,dk$,
$$
\begin{split}
 e^{NsJe_f}Z^0(\alpha)
 &=\exp\left(\frac{\pi x}{12}\sum_a u_a\right)
       \prod_{a=1}^{2F}\prod_{l\ge1}(1-e^{-2\pi x l u_a})^{-1}\\
 &\quad\times
 \sum_{z\in\Lambda}
  e^{2i\alpha\sum_a z_a}\exp[-\pi x\sum_a u_a(z_a-y_a)^2]
                                                        +o(1).    \tag{1}
\end{split}
$$
The error is absolute, uniform in real $\alpha$. This uses
a spin ring or equivalently the parity-projected pair of
fermion traces. Arbitrary fermionic boundary conditions
without the parity projection have a different formula.

### Derivation

Use grid $k=2\pi(m+\nu)/J$, with $\nu=1/2$ in the even
sector and zero in the odd one. Take the $J$ consecutive
indices starting at the first grid point at or after the
cut. At a positive-slope crossing let $m_a$ be the last
filled index, at a negative slope the last empty index,
for seas with any bounded edge displacements. The rank
starts at $r$ and has jumps $-s_a$ just after $m_a$.
Since $\sum s_a=0$, summing these ranks gives the particle
count
$$
                 Jr+\sum_a s_a m_a
              =  Jr+\sum_a s_a(m_a+\nu+1/2).
$$
This holds irrespective of the first grid index. Consequently
$z_a=Jr\,1_{a=1}+s_a(m_a+\nu+1/2)$ runs through the indicated
cosets near the offset, and $\sum z_a$ is the actual number.
Particle-hole partitions at fixed edge counts do not change
it. Moving the $Jr$ term to another coordinate relabels
$\Lambda$ by an integer zero-sum translation. Moving the
cut across one crossing changes its lifted momentum by one
period and $r$ by the compensating signed rank jump. This
again gives an integer zero-sum translation of $y$. An
occupied spectator can therefore matter even when it has
no Fermi point. For zero insertion it disappears from the
formula whenever $Jr$ is even.

For the unshifted negative sea, the [periodic Fourier estimate](../d8_scaling_20261218/CASIMIR.md)
gives the sum of $\pi u_a B_2(\{\nu-Jk_a/(2\pi)\})$ for
$J$ times its excess over $Je_f$, up to $O(J^{-1})$.
It uses only the derivative jumps of the negative energy
sum. The identity $B_2(v)=(v-1/2)^2-1/12$ gives exactly
$\pi u_a[(z_a-y_a)^2-1/12]$ per crossing. At an exact grid
zero either of the two adjacent choices yields that same
energy. Increasing one edge count by one changes this
quadratic by $\pi u_a[2(z_a-y_a)+1]$, precisely $J$ times
the next single-particle energy up to $O(J^{-1})$ by the
linear expansion. Decreasing it gives the reverse difference.
This proves the energy formula for any bounded displacements.

As in [the free trace derivation, section 10](../../codex/work_Cd63d/PROOF.md),
in order of increasing energy near each edge a sea with
fixed count can be excited by moving successive occupied
levels, starting from the last, by nonincreasing nonnegative
integer displacements. These are ordinary partitions with
cost $2\pi u_a$ times their size in the scaled energy.
All fixed partitions are allowed for sufficiently large $J$.
The unrestricted trace relative to the negative sea bounds
the absolute tails: outside the crossing patches the weights
per flip are at most $e^{-cJ}$, and at distance $d\ge2$
mesh spaces from an edge at most $e^{-c d}$, with boundedly
many modes per shell. The normalized negative-sea weight
is bounded. Truncation to a fixed number of mesh spaces,
then letting this number grow, proves (1), including any
grid zeros and both ring parities.

## Check with and without a spectator

**[Numerical.]** Run `python3 offsets.py` in this folder
with NumPy, under one second. The [script](offsets.py)
uses two shifted cosine bands and one flat band of either
sign, so $F=2$ with three orbitals. It compares finite
parity-projected products to (1) at aspects 0.4 and 1.3,
including zero insertion, $\alpha=\pi/(2J),0.34,1.09,\pi/2$.
It cuts the oscillator product at 100 and each Gaussian
sum at 16 integers either side of the floored offset.
The [output](offsets.txt) normalizes absolute error by the
exact bulk-normalized untwisted trace for each case. The
maximum is 0.1072 at $J=128$ and 0.00602 at $J=2048$.
With no insertion and aspect 1.3 the prediction omitting
the occupied spectator divided by the correct one is
1 at $J=2048$ and about 0.9411 at $J=2049$. These are
checks of the free formula on a test symbol.

## Precise outstanding input

**[Open.]** For the interacting reduction at zero insertion,
the [nine-state fermion hypothesis P, section 9](../../codex/work_Cd63d/PROOF.md)
assumes all $2n$ roots and definite endpoint signs. For
the eight-state application one needs its following extension
or an argument reducing to it. Allow $2F$ simple crossings
with $F\le n$ and arbitrary occupied rank at a root-free
cut, keeping the pair separation including doubles. Use
$2F$ in place of $2n$ in the offset lattice and oscillator
count. In (1) above replace $e_f,k_a$ by dressed values,
and $\operatorname{diag}(u_a)$ in the Gaussian by a positive
symmetric matrix $V$ close to the free one. In the oscillator
and prefactor use the absolute eigenvalues of
$V^{1/2}\operatorname{diag}(s_a)V^{1/2}$. Keep the same
background $r$ in the chosen lift. Require the bulk-normalized
trace error to be $o(1)$ for finite aspect intervals as
in P, with no counterterm in the physical Hamiltonian.

The [action estimate](README.md) verifies the smallness,
symmetry and finite positive transfer list assumptions at
$\alpha=0$ for fixed $h$ and small enough $s,t$, and the
[band theorem](../d8_arbitrary_chirality_20261207/analytic.md)
supplies unbounded $F$ with pair separation. The positive
list is exactly the spectrum of $\exp[-s(H_*-JC(t))/W]$.
If the stated extension holds, the heat-trace extraction
of section 11 of P gives the offset-dependent spectrum with
$F$ bosonic chiral oscillators in each direction. The physical
speeds are $bW$ times the scaled speeds. The selected
translations contribute a factor $b$ to the full trace.
This conditional spectral statement does not establish a
local operator correspondence or common velocity.

Proof, test and formulation by Codex (GPT-6), 2026-12-19.
No independent review.
