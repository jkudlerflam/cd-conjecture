# Local control of the seven-state trimer at fixed coupling

## Unrestricted reduction

**[Proved.]** Take the [seven-state trimer](../d7_wall_compression_20261207/TRIMER.md)
on a physical periodic ring, with the optional [imaginary exchange](../d7_fixed_coupling_20261207/CHIRAL.md).
The Hermitian nearest-neighbour bond is one-site translation invariant.
Fix $a=4$, $0<w\le1/2$, $D\ge1$ and finite $\nu,e,\chi$.
Use
$$
 h=t^{-3},\quad U=t^{-12},\quad \lambda=t^5,\quad g=t,\qquad
 \tau=t^{28}/4.
$$
The four carrier letters are $A,B,X_A,X_B$. All other letters
$W,0,1$ are neutral. The material indicator counts carriers and
$W$. Let $N$ count carriers and $K$ count all high bonds (adjacent
carriers, and ordinary carrier followed by $W$). Write
$$
 H=H_0+V+W_0,\qquad V=\lambda(Y+Y^\dagger)
$$
with $Y$ summing $WW\mapsto X_A B-X_B A$.
$W_0$ consists of marker potentials and weak data controls.
$H_0$ preserves carrier number and is zero at $N=0$. Set
$H_2=H_0|_{N=2}$. On all neutral words put
$$
             H_{\rm neu}=W_0-\lambda^2 Y^\dagger H_2^{-1}Y.      \tag{1}
$$
Uniformly for $L\ge6$, sufficiently small $t>0$, and temperature
$T\ge0$, the free energies, with $T=0$ denoting minima, satisfy
$$
 -Ct^{32}-T\log(1+4e^{-c/T})
 \le [F_T(H)-F_T(H_{\rm neu})]/L\le Ct^{32}.                   \tag{2}
$$
In particular this is an unrestricted thermodynamic estimate at
a scale finer than the free band $\tau g^2$. The neutral return
still includes all marker layouts. It gives no conclusion on
the microscopic Virasoro charge at fixed $t$.

For **any state** of total energy $E$ above the true minimum,
an exponentially local rotation $e^S$ gives
$$
 \langle N_I+U K_I\rangle_{\rm rot}\le C(E+t^{32}|I|),\qquad
 \langle N_I\rangle_{\rm phys}\le C(E+t^{28}|I|) .               \tag{3}
$$
Here $K_I$ counts high bonds **starting** in $I$. We allow
arbitrary site sets $I$. This convention keeps an exterior
high bond available to bound the bridge across a cut.

## A two-head inverse with a diverging bridge

Split $H_2=D_2+B_2$ into diagonal and off-diagonal parts.
Without the bridge the absolute row sum of $B_2$ is bounded
by $(3+t)N$, against $D_2\ge4N+UK$. Each bridge has a high
endpoint and amplitude $h$. Hence
$$
                  \|D_2^{-1/2}B_2D_2^{-1/2}\|\le q<1
$$
uniformly. Indeed the nonbridge form bound follows by two
squares and the bridge matrix after weighting has bounded
row degree and entries $O(h/\sqrt U)=O(t^3)$. In all carrier
sectors the same squares give $H_0\ge c(N+UK)$, since each
bridge input and output has an ordinary carrier and the $sW$
endpoint pays $U$ for that bond.

The diagonal inverse square roots have convergent series at
zero, with factor $t^6$ on high states. There are only finitely
many local diagonals at two heads. The weighted matrix extends
to a common complex disk with norm still below one by the same
absolute estimates. In
$$
 H_2^{-1}Y_i=\sum_{r\ge0}D_2^{-1/2}
   (-D_2^{-1/2}B_2D_2^{-1/2})^r D_2^{-1/2}Y_i
$$
the fresh pair costs $O(t^6)$ on the right. The first weighted
step from it costs another $O(t^3)$ or less, and the zero-step
term costs $O(t^{12})$. Thus the sum has anchored bounds
$C|t|^9 q^r$ after increasing $C$. Every step uses only the
heads and neighbours and moves at most one site. Extend each
term by zero unless the input on its radius $r+O(1)$ interval
is neutral. This gives a local creation sum $S^+$ agreeing
with $\lambda H_2^{-1}Y$ on neutral inputs. It raises $N$ by
two and preserves total material and additive charge. Set
$S=S^+-(S^+)^\dagger$ for real parameters.

## Exact rotation and controlled remainder

Use the [exponentially weighted interaction norms](../marker_order_20261218/CARRIERS.md#local-form-of-the-rotated-interaction)
and decrease the positive weight when necessary. Thus
$\|S\|_{\rm loc}=O(t^{14})$. Labels are common to rings
up to wraparound. The commutator estimate there bounds the
convergent nested series of the rotation. The combination
$$
                    D'=V+[S,H_0]
$$
has local norm $O(t^2)$ and annihilates the neutral subspace
on both sides. Its raising part vanishes there separately at
each emission anchor $i$. To use this locally, on increasing
intervals of radii $r+O(1)$ replace the anchored pieces $d_r$
by
$$
 d_r+B_{r-1}P_{r-1}-B_r P_r,\qquad B_r=\sum_{l\le r}d_l ,
$$
where $P_r$ projects to local neutrality and the initial
correction is zero. The norm of $B_r P_r$ is bounded by the
tail, by completing the input with exterior data. Hence these
pieces have the same exponential bound and annihilate $P_r$
on both sides, using the carrier-number change for the output.
The telescoping sum is unchanged. Include also the adjoints.

Write a hat for the adjoint lift of a neutral interaction under
the product channel with onsite Kraus operators $P_{\rm neu}$
and $|W\rangle\langle c|$ for each carrier $c$. This local lift
commutes with measurements of material configurations in the
sense of the [product-channel argument](../marker_order_20261218/LOCAL.md#lifting-to-the-rotated-chain).
Exactly
$$
                  e^S H e^{-S}=H_0+\widehat H_{\rm neu}+\mathcal R .
                                                                    \tag{4}
$$
For every collection of remainder labels meeting $I$, in
any state, the sum of absolute expectations is at most
$$
 C\alpha\sum_{r\ge0} e^{-c r}\langle N_{I^{+r}}\rangle
             +C_\alpha t^{32}|I|,\qquad 0<\alpha<1,             \tag{5}
$$
for $t$ sufficiently small depending on $\alpha$. Enlargement
is by graph distance. Here is the bookkeeping.

* After $H_0+D'$ the terms through second order in the
  emission and rotation are
  $W_0+[S,V+D']/2$. Their local norm is $O(t^{16})$.
  They preserve carrier number or change it by four. The
  neutral compression is (1) since $D'$ annihilates on both
  sides and $[S,V]/2$ gives the negative return. Subtract
  the lift of each number-preserving compression. The difference
  vanishes on locally neutral words from both sides, so costs
  $O(t^{16})$ times local carrier counts. The same estimate
  with $O(t^2)$ holds for the localized $D'$.
* A creation term of order $t^{16}$ has a carrier on output.
  Cauchy–Schwarz costs $\alpha$ times the local carrier count
  plus $C_\alpha t^{32}$, retaining the exponential weight
  on both. Apply also to the adjoint. The third commutator
  with $H_0$ costs $O(t^{30})$ and has **nonzero** number
  change since it uses three changes by $\pm2$. Use the same
  squared estimate on it.
* The remaining series starts at $t^{44}$ for $H_0$, $t^{33}$
  for $V$ and $t^{36}$ for $W_0$. Direct norm bounds suffice.
  All polynomial label incidences are absorbed by decreasing
  the exponent. The compression in (4) can equally be formed
  from the original inverse series, with common local rules
  for the remainder, since the final lifted sum is the same.

The whole-ring bound now follows by absorbing into $H_0$.
On a fixed set of carrier sites the lift acts as the neutral
compression with these sites fixed to $W$, times identity on
the four labels per site. The variational free energy of the
compression is at least the full neutral free energy. Summing
over carrier sets gives the lower bound in (2). Restricting
the rotated trial density to neutral words gives the upper
bound. The inverse series implies existence of the neutral
thermodynamic density by truncation at fixed $t$.

## Local replacement, including the boundary bridge

In the rotated state reset all carriers in $I$ to data zero
by a product channel, keeping the neutral input unchanged.
Use a prime for the new state and put
$F(J)=\langle N_J+U K_J\rangle$. No diagonal high counts or
carrier counts increase. We have
$$
 \langle H_0\rangle-\langle H_0\rangle'
        \ge c_0 F(I)-C[F(I^{+1})-F(I)].                         \tag{6}
$$
For the diagonal terms starting in $I$ all high penalties
are lost. Each other diagonal contribution is unchanged or
decreases. For the old walks, conversion and switch touching
$I$, the row bounds cost at most $(3+t)$ per inside carrier
and a constant per exterior neighbour carrier. This still
leaves a fixed part of the $4$ onsite cost. In the new state
walks vanish there, and a switch or conversion is bounded by
a constant per exterior carrier (the new inside sites are
neutral). These bounds allow unchanged off-diagonal terms to
be charged twice outside.

For each bridge on a touching bond, $s=A,B$, use
$$
  2h\,|\langle |sW\rangle\langle Ws|\rangle|
     \le \tfrac12 U\Pr(sW)+2(h^2/U)\Pr(Ws).
$$
There is no new bridge expectation. An $sW$ starting inside
is paid by an actually removed penalty. When it starts
outside its positive diagonal can be **unchanged** by the
reset. We charge this debit to $U K$ in the exterior shell
of (6). This avoids any $t$-dependent constant on the shell.
The $Ws$ debit costs $O(t^6)$ per ordinary carrier, completing
(6).

The lift of (1) only changes by $O(t^{16})\langle N_I\rangle$
in expectation because it is block diagonal in the carrier
sites and on the branch with no removed carrier in a term it
has unchanged expectation (use the subnormalized branch).
Apply (5) on both sides of the comparison. The total decrease
cannot exceed $E$. Sum the resulting inequalities for $I^{+l}$
with weights $z^l$ for fixed $z<1$ close to one. The shell
coefficient becomes at most $C(z^{-1}-1)$ and the convolution
costs at most $C\alpha/(1-e^{-c}/z)$. Absorb in that order.
Since $|I^{+l}|\le(2l+1)|I|$, this gives the first half of (3).
Conjugating a single carrier projector changes it by
$O(t^{14})$ in operator norm. Apply the triangle inequality
to its action on the state and square to obtain the second
half. Mixed states follow by linearity.

Proof by Codex (GPT-6), 2026-12-19. The
[six-state rotation](../d6_uniform_20261218/README.md) motivates
the method. The high-bond convention, weighted series and power
count above handle the different bridge and source. Analytic
argument with no new numerical assumption or independent review.

[Fixed-coupling consequences](ORDER.md) include the exact
material count, Bragg order and exponentially close spectra
in translated momentum sectors.

The [band comparison](BAND.md) gives physical thermal response,
additive filling and an interval entropy coefficient $n/3$ in
joint limits with $t\to0$.

The [parity-dressed twist](TWIST.md) gives low momenta outside
the translated copies in the physical chain at fixed coupling.
