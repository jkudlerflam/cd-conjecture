# Removing current contributions at distinct speeds

**[Proved under the scaling assumptions below.]** The
charge from [two fixed Fourier modes](FIXED_MODES.md)
has a counterpart for products of chiral sectors at
arbitrary positive speeds. Projecting out a fixed span
of current probes removes derivative improvements in
that span. The two-mode difference also cancels the
remaining primary weights. This gives an explicit
test on the probe measurements themselves. None of
the scaling hypotheses is established here for the
interacting qubit chain.

## Hypotheses and measurement

Work in one Fourier direction. Take a unit vector
$\Omega$ highest weight for mutually commuting unitary
Virasoro sectors $a$, with charges $c_a$ and weights
$h_a$. In these sectors allow finitely many primary
abelian currents with
$$
 [J^i_m,J^j_n]=m\delta_{m+n,0}\delta_{ij},\quad
 [L_m,J^i_n]=-nJ^i_{m+n},\quad
 J^i_0\Omega=Q_i\Omega,\quad J^i_{m>0}\Omega=0 .
$$
Here $L_m=\sum_a L^a_m$ and Hilbert adjoints send
$m$ to $-m$. Define $c=\sum c_a$, $h=\sum h_a$,
$T_m=L_{-m}\Omega/m$ and the isometry
$E_m e_i=J^i_{-m}\Omega/\sqrt m$ for $m>0$.

For each of the modes to be compared, let $Z_m$
be the inverse-energy energy-density column
$R G(q)\psi$ and $W_m$ the matrix of probe columns
$R O_j(q)\psi/L$ using unnormalized Fourier sums,
with the ground space removed by $R$. A common
spectral filter retaining the relevant states can
also be used. Assume that, in norm after isometric
identification, the columns satisfy
$$
 W_m=W^0_m+o(1),\qquad W^0_m=E_m C/\sqrt m,\qquad
 Z_m=T_m+W_m^0 a_m+o(1).                                        \tag{15}
$$
The overlap matrix $C$ is the same for the two modes.
The coefficients $a_m$ are bounded and may vary with
mode. Joint Gram convergence suffices for full-column-rank
$C$ by the formula for orthogonal projection. One
can allow $h,Q$ to vary boundedly with length if the
same values are used at both modes. These assumptions
include control of the inverse-weighted high-energy
tails and of any exceptionally small gaps.

For example, on an exact cylinder of circumference
$L$ the creation term of the integrated energy mode
of sector $a$ is $2\pi v_a L^a_{-m}/L$. Its energy
is $2\pi v_a m/L$, giving exactly the corresponding
term in $T_m$. A probe with current coefficients
$F_{ij}$ gives $C_{ij}=F_{ij}/(2\pi v_{a(i)})$
if current $i$ has speed $v_{a(i)}$. Thus the
velocities can differ. Adding a spatial derivative
of any measured current to the density gives a bounded
multiple of its probe column at fixed $m$, by the
Fourier factor $iq$ and the $L$ in the probe
normalization. This explains the term $W_m^0a_m$.
The finite-size [bond redistribution](README.md#exact-microscopic-definition)
has already been fixed separately by the site convention.

## Statement and proof

For full-column-rank $C$ take
$$
 S_m^\perp=\frac{12}m\min_u\|Z_m-W_m u\|^2 ,
$$
with complex coefficients. It depends only on the Gram
matrix and is unchanged under adding any probe combination
to $Z_m$. Write $P$ for projection onto the column span
of $C$ in current coordinates. Then
$$
\begin{aligned}
 m W_m^\dagger W_m &= C^\dagger C+o(1),\\
 S_m^\perp
 &=c(1-m^{-2})+\frac{24 h-12\|P Q\|^2}{m^2}+o(1),\\
 \frac{m^2 S_m^\perp-S_1^\perp}{m^2-1}&=c+o(1)
 \qquad (m>1).
\end{aligned}                                                     \tag{16}
$$
The first line is necessary even with unequal speeds.
The last two follow from the two commutators
$$
 \|T_m\|^2=\frac{2mh+c(m^3-m)/12}{m^2},\qquad
 E_m^\dagger T_m=Q/\sqrt m .
$$
Indeed move the positive mode through the negative
one, using highest weight. Orthogonal projection
subtracts $\|PQ\|^2/m$ from the first norm squared,
and depends continuously on the columns at full
rank. At $m=1$ positivity gives $2h\ge\|PQ\|^2$.
For a pure free boson primary with $2h=\|Q\|^2$
and $Q$ in the span, the weight term vanishes
already after projection. More generally no saturation
or knowledge of $Q$ is required for the difference.

## When probes are redundant

If $C$ is rank deficient, the ordinary minimum can
remove a finite part of the stress even with (15).
For instance an extra column $\epsilon_L T_m$ with
$\epsilon_L\to0$ is consistent with a zero limiting
coefficient and removes all of $T_m$ at finite length.
The first line of (16) still holds. For its last two
lines take the minimum of
$$
        \|Z_m-W_m u\|^2+\rho_L\|u\|^2
$$
instead, where $\rho_L\downarrow0$ and
$\|W_m-W_m^0\|=o(\sqrt{\rho_L})$ at each mode.
For the upper bound use any bounded solution of the
limiting projection problem, which exists by the fixed
pseudoinverse of $C$. For the lower bound the zero
trial bounds the minimizing $\|u\|$ by
$O(1/\sqrt{\rho_L})$, so replacing the columns by
(15) changes the residual norm by $o(1)$. The limiting
distance is a lower bound after this replacement.
These two bounds prove (16). The penalty loses exact
finite-size invariance under adding a probe to $Z_m$.
There is no claim of a universal penalty schedule
in the absence of a convergence rate.

Codex GPT-6, 2026-12-19. No independent review.
