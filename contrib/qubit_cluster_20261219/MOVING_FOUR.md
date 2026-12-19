# Uniform quartet estimates for a moving source

**[Proved.]** Work at the [real resonance](RESONANT_ANGLE.md)
$H=h_c$ and zero chemical excess. Write $G(k)$ for the
four-particle fibre of $\mathcal M_c+\sin(2k)\mathcal I$
with phase $e^{-4ikx}$ at the left particle, the phase
of the physical source. Thus $G(0)=G_0$. Let $F(k)$
be the quartet of (26) at these parameters. Define
$$
     X(k)=\sup_{v\ {\rm finite}}
       \{2\operatorname{Re}\langle F(k),v\rangle-
                                  \langle v,G(k)v\rangle\}.
$$
For $|k|$ sufficiently small, $G(k)\ge c' k^2 I$
and the variational solution exists in the energy
completion, uniformly bounded in energy and sup norm.
There is a uniform power rate in [(32)](FOUR_DECAY.md)
for these solutions. In particular $X$ is even and
Hölder continuous near zero. Moreover **(35)–(36)
hold in the moving energy with the $|k|$ error
deleted**. The distinction matters for tilts that
vanish only as an inverse power of a logarithm.

## A uniform energy at nonzero total momentum

Use the moving profiles $W_c$ from (W), writing
$g=v/W_c$ on the octant. By the
[circulation inequality](CIRCULATION.md), the energy
is comparable to the real tagged sum in this fibre.
Indeed $N=4$ is fixed. Use broad center packets
on each finitely supported relative vector and
pass to the bulk, so all line estimates apply with
the indicated phase.

For a legal unit move carrying spacings $y$ to $z$
and changing the left position by $a$ use
$$
              \nabla^{(k)} g=e^{-4ika} g(z)-g(y).
$$
By (18) with the moving profiles the real form
controls the sum of these squared differences.
Conversely it is bounded by their sum and the two
exponential costs of (13) with uniform constants.
The latter costs are also bounded by the real form,
by the triangle argument of
[the power approximation](FOUR_DECAY.md). The two
interior moves have $a=0$ so that argument is
unchanged. The nearest steps keep the relative profile
weights bounded above and below.

Move the four particles one step right, starting at
the rightmost. This gives a four-edge loop of
spacings with total phase $e^{-4ik}$. Telescoping
and summing the squares over starting triples costs
at most a constant times the phased gradient sum,
as each edge occurs with bounded multiplicity.
Hence this sum controls $k^2\|g\|_2^2$. It follows
also that ordinary particle differences are controlled
by removing the phases; conversely ordinary differences
and that same mass term pay for phased differences.
Change to the three axis directions as in (13).
We have proved uniform comparability with
$$
     \sum|\nabla g|^2+k^2\|g\|_2^2+
       \sum_{i,j,l\ge2}(\xi^{i+j}+\xi^{j+l})|g(i,j,l)|^2.
                                                                    \tag{39}
$$
The sup estimate (10) follows uniformly. So does the
energy-space solution. Its tail estimate uses precisely
the proof of (32), putting the extra mass term into
the shell energies. All constants are uniform. For
complex entries the cutoff identity takes the real
part of the product with each entry. At $k\ne0$
the solution is the ordinary inverse on square
summable vectors.

Complex conjugation sends both the fibre and the
source to those at $-k$, so $X$ is even. For two
nearby $k,k'$ compare the two objectives on finite
approximants of size $R$ at the respective parameters.
The loss to either supremum is $O(R^{-2\delta})$
by (32) and completing the square. The change of
each objective on either test is at most
$C(1+R^3)|k-k'|$ by finite hopping, the uniform
sup bound and analyticity of the column in the
weighted norm. Optimizing $R$ gives a positive
Hölder exponent, without assuming differentiability
at zero.

## Growing-cube tests with the phase retained

For the amplitude $a(y)$ of [the power comparison](FOUR_RATE.md#testing-a-growing-collection-of-quartets)
use the same multiplier $e^{4ikx}$. In (35)
replace the left side by the norm of $\psi_R a$
in $G(k)$ and the right side by
$$
     C\sqrt m\left(\sqrt{\log R}+
                         P(R)(\sqrt\rho+e^{-c'R})\right).       \tag{40}
$$
To verify the estimate use the moving profiles
throughout. In comparing two tuples with a shift
$d$ of the left particle, the multiplier in the
second mean at $x+d$ times $e^{-4ikd}$ equals
the multiplier of the first at $x$. Thus use
exactly $\nabla^{(k)}$ in the common-input estimate
on $a/W_c$. The exterior profile error is uniformly
exponential in the collar. There is no phase or
profile replacement. The bound on the cutoff
gradient and the two exponential terms is unchanged
because it uses only squared amplitudes. Apply the
upper estimate by phased differences and exponential
terms **before** changing to (39).

Consequently for $h=h_R$ approximating $G(k)^{-1}F(k)$
the residual obeys
$$
 |\langle A_{F(k)-G(k)h;k}\rangle/L|
 \le C\sqrt m\left(
 R^{-\delta}\sqrt{\log R}+P(R)(\sqrt\rho+e^{-c'R})\right).        \tag{41}
$$
The energy-dual proof of (36) now uses (40). All
estimates apply to arbitrary many-body inputs,
with vanishing seam terms in the thermodynamic
limit first.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
