# The packed-edge crossover on the physical qubit chain

**[Proved.]** Take the **microscopic** uniform nearest-neighbour
bond [(23)](REDUCTION.md) with fixed $u\ge139/200$ and
$\mu=4u-14/3-2z$. Write $f_{\rm spin}$ for its unrestricted
thermodynamic free energy per site in the original penalty
units, including temperature zero. Use the subtraction
$$
  \mathsf P(z,\tau)=-\frac2{\epsilon^2}
       f_{\rm spin}(\mu,\epsilon;\epsilon^2\tau/2)
        -2-\frac{2+\mu}{2}-\frac{u^2\epsilon^2}{2}.
$$
For $\lambda\downarrow0$, $0<|\epsilon|=o(\lambda)$
and fixed $b\in\mathbb R$, $t\ge0$,
$$
  \lambda^{-3}\mathsf P(\lambda^2 b,\lambda^2 t)
                   \longrightarrow \tfrac12\mathcal P_u(b,t) ,  \tag{41}
$$
with the [Fermi integral (37)](HOLE_EDGE.md). At zero
temperature, $\epsilon^2\ll z\ll1$ gives the sharp law
$$
       \frac12-\langle n\rangle_{\rm spin}
                    \sim\frac{\sqrt z}{4\pi\sqrt u}.
$$
At positive scaled temperature the deficit and the
entropy, divided by $\lambda$, tend respectively to
$\partial_b\mathcal P_u/4$ and $\partial_t\mathcal P_u/2$.
These conclusions include the candidate ratio $u=1$
near its packing edge, not a calculation at the proposed
two-mode density. No particle count or parity is imposed.

There are also uniform ground-state estimates in a bounded
$z$ interval. For $z\le C_0\epsilon^2$ the absolute density
deficit is $O_{C_0}(|\epsilon|)$. For $z\le-C_1\epsilon^2$
with $C_1$ sufficiently large,
$$
             |\mathsf P(z,0)|\le C\epsilon^4,\qquad
       \left|\tfrac12-\langle n\rangle_{\rm spin}\right|
                          \le C\epsilon^4/|z| .                   \tag{42}
$$
These small errors permit virtual fluctuations at nonzero
pairing.

## Reduction at positive temperature

Use [the rotations through order five](REDUCTION.md#local-expansion-and-competing-sectors)
uniformly in the indicated bounded chemical interval. The
scaled norm error is $O(\epsilon^4 L)$. The restriction to
the blockade $P$ there works for bulk free energies with
additional scaled error
$$
                     O(\tau e^{-c/(\epsilon^2\tau)}) .
$$
Indeed the same gated form lower bound works in each pattern
of $m$ failed physical bonds after replacing their occupied
endpoints by zero. By interlacing under that isometry each
trace is at most the full retained $P$ trace times
$\exp[-cm/(\epsilon^2\tau)]$. Sum over at most
$\binom Lm$ patterns. Compression to $P$ gives the reverse
bound. For the ensuing bulk comparison open constrained
intervals may replace periodic ones. A cut costs bounded
terms and embeds the periodic space in the open space.
Padding by a fixed number of empty sites gives the
reverse trace estimate, with bounded terms at this seam.
Take the thermodynamic limit at each fixed choice of
parameters.

The retained scaled operator on $P$ after adding $2L$ is
$K+\epsilon B+\epsilon^2 C+\epsilon^3 F$ in (24).
The fourth-order coefficient $C$ has diagonal density
$-u^2/2$ on either perfect alternating configuration.
To see this before gauging, both pair creation and
annihilation in $T$ vanish there, as does the first
rotation generator. The diagonal expectation after
that rotation is unchanged exactly. The remaining
second-order off-block column there is the physical
hop in $W$, one image per bond with amplitude of
modulus $u/2$ and penalty 1. The second rotation
therefore changes the fourth-order diagonal by
$-L u^2/4$ before multiplying by 2, by the usual
two commutators or direct square completion.
Subsequent generators through order four have zero
diagonal contribution there, since the first coefficient
has vanished and commutators with the penalty have zero
compression. This proves the claimed subtraction.

## Smallness of the number-changing column

Work in the direct sum of squeezed open chains (33)
over counts. Set $\mathcal G=G+C_2 I$ for a fixed
end correction large enough that
$\mathcal G\ge c D\ge0$ by (35). For a normalized
vector write $d=\langle\mathcal G\rangle$,
$k=\langle h\rangle$. In the original constrained words,
the number of bonds $00$ is $h+O(1)$, since
$h=L-2N+1$. Every such bond corresponds to a distinct
hole up to an end convention: encode a particle and
its following zero by a single occupied site, leaving
all other zeros as holes, with an extra terminal zero
before encoding. Each $00$ contributes its right zero.
A bounded separation remains bounded in this encoding.

In particular the summed probability per chain of
two $00$ bonds in a fixed-size window is at most
$C d+O(1)$. On the squeezed chain count pairs of holes
a bounded distance apart. Extend amplitudes
antisymmetrically with norm preserved. Telescope one
coordinate to coincidence with the other, where the
value is zero, and apply Cauchy-Schwarz over the bounded
distance. After summing, each allowed nearest move
has bounded multiplicity since there are only boundedly
many possible nearby partners. A step onto an occupied
site has its diagonal Dirichlet payment in $D$. This
proves the bound uniformly in particle count.
Equivalently use ordered coordinates and telescope
only to the next hole, counting adjacent-in-order
pairs within the window; these dominate the window test
up to bounded multiplicity.
The alternating pair source $B$ in (24) has a $00$
bond even at the end with more particles: the two
particles are distance three apart. At the other end
there are several such bonds. Local Cauchy-Schwarz
and summation therefore cost $C\sqrt{(k+1)(d+1)}$.
For any other bounded local term changing the count
by at least two, the end with fewer particles has
at least four extra $00$ bonds away from boundaries:
include the bonds meeting the changed sites and use
the blockade and unchanged exterior occupations.
This gives $C\sqrt{L(d+1)}$. All terms of $F$ are
of this type. The count-preserving terms of $C$
after the alternating subtraction cost $C(k+1)$.
An off-diagonal change preserving the count cannot
start on a locally alternating interval, because the
number of $00$ bonds there cannot change and the
exterior fixes the phase. For diagonal terms group
two consecutive sites, so the perfect values cancel
on either alternating word. The local expansion can
be taken translation invariant before the gauge, which
does not change diagonal values. End terms have bounded
norm.

Thus for $0<\eta<1/2$,
$$
 \left|\left\langle\epsilon B+\epsilon^2(C+Lu^2/2)
                              +\epsilon^3 F\right\rangle\right|
     \le\eta d + C\eta^{-1}(\epsilon^2 k+\epsilon^4 L)+O_\eta(1).
                                                                    \tag{43}
$$
All tests apply to superpositions across sectors. No
estimate used the total system size as a lower bound
on any excitation energy.

## Transferring the pressure

After subtracting the packed background, (33) and (43)
sandwich the retained operator between
$$
          (1\pm\eta)G-(z\mp C\epsilon^2/\eta)h
                   \ \pm C\epsilon^4 L/\eta+O_\eta(1).
$$
Use min-max and (40), or directly the variable-length
trace proof. The corresponding bulk pressures without
the additive errors are
$$
   (1\pm\eta)P\left(
         \frac{z\mp C\epsilon^2/\eta}{1\pm\eta},
         \frac{\tau}{1\pm\eta}\right) .
$$
Take $\eta=|\epsilon|/\lambda$. The shifts in the
scaled chemical argument vanish, and
$\epsilon^4/\eta=o(\lambda^3)$. Monotonicity and
continuity of the scaled limit in (37) give (41),
including $t=0$. Convex secants give the derivative
statements since $\mathsf P_z=1-2\langle n\rangle$
and $\mathsf P_\tau$ is the physical entropy per site.
They cover both one-sided derivatives.

For (42) take $\eta$ fixed. Both comparison pressures
are zero once $z\le-c_3\epsilon^2$. Secants of length
$|z|/2$ give the density bound if $C_1>2c_3$, enlarging
the bounded chemical interval if needed. For
$|z|\le C_4\epsilon^2$ the two pressures are
$O_{C_4}(|\epsilon|^3)$ by (38). Secants of length
$\epsilon^2$ give the remaining density estimate.
This proof uses the [integer window check](HOLES.md#reproduction)
and the [microscopic coefficient verification](REDUCTION.md).
Codex GPT-6, 2026-12-19. No independent review.
For a finite test run `OPENBLAS_NUM_THREADS=1 python3 packed.py`
with NumPy and SciPy in a few seconds. The [check](packed.py)
uses all $2^L$ configurations for $L=8,12$ at $u=1,\mu=1/2$
on the packed side. The [errors](packed.txt) decrease by
about 64 per halving in this test, faster than (42) requires.
