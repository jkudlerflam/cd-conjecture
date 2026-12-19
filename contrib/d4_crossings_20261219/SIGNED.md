# A negative second channel for the four-state quadratic transfer

**[Proved, including interval signs, unrestricted fixed-ring
leading coefficient.]** Under the same even-length selection
and Clifford ground hypotheses as in [the positive second
channel](SECOND.md), one can realize
$$
       B=\int_0^\infty(1-\eta e^{-g s})
                          f_n(s)f_0(s)^t\,ds                     \tag{13}
$$
for **every** $\eta\ge0$ and every $g>0$. The signed
weight can even change sign in the interior. The original
four physical states, translation invariance and
nearest-neighbour range suffice. The extra negative
contribution is a determinant of a transition matrix
between *different* wall labels. The corresponding
virtual excitation energies remain positive.

Take $n\ge2$ even, $L=(n+4)J$ with $J\ge3$. Take
$U\to\infty$ first and then $\lambda\downarrow0$.
Here the spectator splitting precedes the mobile data
splitting at order $\lambda^2$. No claim about the number
of crossings of (13) is needed for the construction.

## Physical modification

Use [the junction notation](../d4_domain_reader_20261219/JUNCTION.md#physical-bond).
Let $Q=\exp(-i\pi Z/8)$, $U_x=Q\otimes I$ on XY and
$U_y=I\otimes Q$ on YX. Make the following changes to
bond (14).

1. Conjugate the high XY and YX tests by $U_x,U_y$
   respectively. In particular the YX test now has
   Pauli product $X\otimes Y$. Conjugate both allowed
   [wall vectors](SECOND.md) by $U_y$ and denote them by
   $\omega,\omega'$. The wall price is
   $\mu P_{YX}+g(P_{YX}-|\omega\rangle\langle\omega|)$.
2. Keep the same [real path data](README.md#exact-model-and-payload)
   in species convention $U_x H_s=c_s H_s$,
   $c_s=Q_{ss}$. For the literal forward moves from
   species $s$ to $q$ multiply each old physical
   amplitude by $c_q/c_s$, with conjugate phases on the
   reverse moves. This is a two-site rule. In the
   $H_s\to XX$ rows $q$ is the label of the second
   output X. In $YY\to H_q$ rows the first input
   Y has label $1-s$. In this way the free data in
   both groups stay in their original bases. The mass
   and any group field are unchanged.
3. Use the following source with its adjoint at
   strength $\sqrt{U\lambda}$:
   $$
         V=U_x V_0\left(|p\rangle\langle\omega|
                      +r|q\rangle\langle\omega'|\right).
   $$
   Here $r\ge0$ and the two vectors in wrong XY
   coordinates are
   $$
   \begin{aligned}
     x_0&=(54-7\sqrt{94})/130,\quad
     y_0=(42+9\sqrt{94})/130,\\
     c&=\sqrt{(1+x_0)/2},\qquad s_0=\sqrt{(1-x_0)/2},\\
     p&=(c-i s_0,c+i s_0)^t/\sqrt2,\quad
     q=(1,1)^t/\sqrt2 .
   \end{aligned}
   $$
4. Use $-e\lambda^{3/2}(P_{XX}+P_{YY})(X\otimes Y)$
   with $e>0$ in place of the order-$\lambda^2$
   spectator term.

These are the same two extra real controls $g,r$ and
the same generic 23 reversible pairs and eight bond
diagonal positions as for [the positive channel](SECOND.md),
with an optional site field counted separately. There
is a large ratio $U/(2|h_{00}|)$ when $h_{00}\ne0$
between transitions changing both letters. The axes
and phases above are fixed choices. In particular this
does not reduce the tuning cost of any crossing claim.

## Wall matrix elements

The high calculation is the [same four-copy
inverse](../d4_domain_reader_20261219/JUNCTION.md#reduction)
in the locally rotated basis. Use $x,y$ for the two
contact signs, zero if absent. The two by two inverse
on wrong XY coordinates, with at least one contact, is
$$
              G(x,y)=[dI+(X+fY)/2]^{-1}
$$
with $d,f$ from (15) there. When neither head touches,
the two signs of the exterior operator have matrices
$$
 G_b=(3I/2+X/2-b(X+Y)/(2\sqrt2))^{-1},\qquad b=\pm1 .
$$
In these formulas $X,Y$ inside a matrix are **unrotated
wrong-pair coordinates**. On the two physical exterior
bits the sign operator is now $X\otimes Y$ by conjugation.
For coefficient bookkeeping set $G(0,0)=(G_++G_-)/2$
and retain $(G_+-G_-)/2$ separately.

For $a=p,q$ put $F_a(x,y)=\langle a|G(x,y)|p\rangle$.
These coefficients are real since the matrix elements
of $I,X,Y$ in that order are $(1,x_0,y_0)$ for $p$
and $(c,c,s_0)$ for $q$. The exterior coefficient
in the $pp$ element is zero. Indeed
$$
 \langle p|G_b|p\rangle=
 \frac{3/2-x_0/2+b(x_0+y_0)/(2\sqrt2)}
      {7/4+b/(2\sqrt2)}
$$
is independent of $b$ by $9x_0+7y_0=6$.
The exterior coefficient for $qp$ is nonzero and
will be treated below.

Form $D_a$ by the [joint-response formula](../d4_domain_reader_20261219/JUNCTION.md#joint-response)
applied to $F_a$, subtracting both one-sided parts.
The [interval computation](signed.py) gives
$$
 1.8966\,10^{-5}<\det D_p<1.8967\,10^{-5},\qquad
 -1.7902\,10^{-6}<\det D_q<-1.7901\,10^{-6}.
$$
Use $\eta=-r^2\det D_q/\det D_p$ in (13).

## Why the exterior term is harmless at this order

Work in the selected layouts with every path in its
ground multiplet and every wall in $\omega$. The
first-order compression is scalar since the $pp$
exterior term vanishes and the usual two terminal
turns have zero ground compression. The intermediate
order $\lambda^{3/2}$ now fixes the ground state of
the [spectator path](../d4_domain_reader_20261219/SPECTATOR.md)
on every tape. Its coefficients are $e(1-p_i)>0$.
Even length gives a nonsingular skew tridiagonal
matrix by pairing consecutive sites in its Pfaffian.
Thus the spectator Majoranas have a unique ground
state in their irreducible factor and definite parity
on each tape. All the active Majoranas remain. Terms
through excited **path or wall** states containing a
spectator perturbation cost $O_L(\lambda^{5/2})$
or smaller in the effective energy. Projection of
the order-$\lambda^2$ operator to the selected spectator
states also costs at most $O_L(\lambda^{5/2})$ from
its off-diagonal part, by the $\lambda^{3/2}$ gap
on a fixed ring.

At second order a wall excitation must be removed on
the same wall. Consider its extra exterior term, which
appears only away from both terminal positions. In
the prefix gauge let $B_i=Z_c\beta_i$, $C=Z_c P_b$,
where $P_b$ is tape parity. All $B_i,C$ commute with
the unperturbed path, including the asymmetric hops,
species mass and scalar field. At a left path position
$j<n$ the exterior $X_n$ is unchanged by the gauge and
equals $i C B_n$. At a right position $j>0$ the exterior
$Y_1$ becomes $-B_1$. The full extra operator, besides
its scalar and wall matrix elements, is therefore
$$
      (I-|n\rangle\langle n|)\,i C B_n
          \quad\otimes\quad
      (I-|0\rangle\langle0|)\,(-B_1).
$$
It reverses spectator parity at each adjacent cell.
The regular terminal operators preserve these parities,
since they are position projectors or species turns
$Y_c$ or $X_cP_b$ times projectors, commuting with the
product of all $n$ spectator generators for even $n$.
All mixed contributions with just one exterior factor
vanish on final projection. With two exterior factors
the displayed involutions commute through the heat
kernel and through the position projectors, then square
to one. What remains is scalar on ground data. Indeed
for either endpoint projector $P_j$ the contraction
through each path eigenspace with two $P_j$ insertions
is scalar by the [terminal argument](../d4_domain_reader_20261219/PAYLOAD.md#two-extra-clifford-generators).
The same holds for $I-P_j$ by expansion, also for
the ground intermediate space.

For the remaining terms use the [second-channel
calculation](SECOND.md#derivation) with two different
real response matrices. The two channels contribute
$-2\det D_p$ and $-2r^2\det D_q$ multiplying the same
product of the two antisymmetric terminal contractions.
Only the second has the extra positive excitation cost
$g$. The zero- and one-path parts are scalar by the
same real contraction argument. This proves (13)
with common coefficient $-2\det D_p$ in the convention
of (17). The active bilinear preserves the chosen
spectator spaces. No excited wall with zero energy
or negative spectral weight in the underlying physical
resolvent is required.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 signed.py` here with NumPy and
[python-flint](requirements.txt) in under one second.
The [script](signed.py) computes both determinant signs
at 240 bits and separately inverts the complete local
six-site charge arrays in the physical basis. It checks
both wall matrix elements at all four combinations of
touching and absent heads including the nonzero exterior
term. [Output](signed.txt).
