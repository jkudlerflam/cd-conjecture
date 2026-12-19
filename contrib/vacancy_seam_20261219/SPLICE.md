# Several changes of material length with a common bulk

**[Proved.]** Use the one-vacancy lift of the
[conditional estimate](CONDITIONAL.md), unit hopping
and occupied interaction $s h_{\rm mat}$ at zero
chemical potential. The finite-dimensional material
bond is fixed and the particle count is unrestricted
in the definition of the absolute cover minimum
$E_L$. Use a unit vector $\Psi$ of definite count
$N$ in [(11)](WINDOW.md), with any fixed window
constant. Write $\rho$ for its internal density matrix.

An elementary operation inserts or deletes one
material letter, changing $N$ by $\epsilon=\pm1$
and the physical circumference by $2\epsilon$.
On the material list use any isometry $T$ supported
on a bounded interval about that change, transporting
all other tensor factors in their order. A passive
register may retain erased letters. One can also
make bounded internal changes without changing
length. Take any bounded number of such operations,
at **arbitrary label positions**, with total signed
change $q$ and composite internal isometry $T_*$. Then
with
$$
        B_* = T_*^* H_{{\rm mat},N+q} T_*-H_{{\rm mat},N},
        \qquad H_{{\rm mat},n}=\sum_{i=1}^n h_{i,i+1},
$$
one has
$$
 E_{L+2q}\le \langle H_L\rangle_\Psi-\frac{4q}\pi+
                            s\alpha\operatorname{Tr}(\rho B_*)+o(s).
                                                                    \tag{24}
$$
More precisely the right side is an upper bound for
a trial energy of count $N+q$ with internal density
matrix within $o(1)$ in trace norm of $T_*\rho T_*^*$,
including the passive registers. If that ideal density
matrix is supported in an invariant material sector
at the end, the trial can be restricted to that sector
at the same accuracy. Here a sector is an internal
subspace reducing the lifted Hamiltonian. The errors
are uniform as $L\to\infty$ followed by $s\downarrow0$
for fixed bounds on the number and size of the changes.

Thus when $q=0$ one may transfer a rank from one end
of a long arc to the other without paying an error
proportional to the distance. This applies to states
near the unrestricted minimum. It does not assume
that the minimum among states in an arbitrary
prescribed sector meets (11).

## One change

Use $U$ of [(20)](INTERACTION.md). With $H'$ the
target lifted Hamiltonian, combine [(14)](KINETIC.md)
and (20) to get
$$
 \langle U\Psi,(H'-E_L+4\epsilon/\pi)U\Psi\rangle
 = \langle\mathcal U\Psi,\mathcal U(H_L-E_L)\Psi\rangle
    +s\alpha\langle T^* H_{{\rm mat},N+\epsilon}T
                                   -H_{{\rm mat},N}\rangle+o(s).
$$
Here $\mathcal U$ acts on charge only, and the
origin average is a passive direct sum.
The first term on the right equals
$\langle H_L-E_L\rangle+o(s)$ by polarization in
[(18)](OUTPUT.md), since $(H_L-E_L)\Psi$ stays in
(11) and has norm at most $C_0s$. The squared norm
on the left before applying the generator is
$1+o(1)$. All terms after the displayed scalar
shift are $O(s)$, so normalization costs $o(s)$.
This avoids multiplying a norm error by an extensive
energy. Equation (18) with arbitrary internal tests
gives the claimed trace norm estimate by duality.
For a same-length isometry apply it directly and
use the ordinary single-rank contact estimate of (11)
on the boundedly many changed terms.

The offset $D$ in (12) is first fixed sufficiently
large for any desired accuracy in units of $s$,
then $s$ is taken small and $L$ sufficiently large.
These choices are uniform over the stated inputs.
Equivalently choose a diagonal sequence of accuracies
tending to zero in that order. All the ensuing
little-oh assertions about trials have this meaning.

## Keeping the outgoing state usable

Apply the one-step bound to a ground vector at $L$
with a trivial inserted letter and to one at $L+2$
deleting a letter into a register. All changes have
bounded material cost. We obtain
$$
                  |E_{L+2}-E_L+4/\pi|\le C s .                 \tag{25}
$$
This statement requires neither a length derivative
nor a choice of preferred particle count. In
particular a trial after finitely many changes,
if it obeys the claimed upper bound, has energy
at most $E_{L+2q}+C' s$ for a constant determined
by the original window and the number and sizes
of the changes. The material difference is a sum
of bounded one-step differences pulled back by
isometries, of bounded overall norm.

Before another operation, project the trial to
the analogous spectral window with constant $K$
on its current ring, normalizing again. For
$K>2C'$ the discarded probability is at most
$C'/K$ by positivity, the energy cannot increase,
and the trace norm change of the internal state
is at most $2\sqrt{C'/K}$. Indeed the two pure
vectors have overlap equal to the square root of
the retained probability, and restriction contracts
trace norm. Particle count is preserved. All
windows include passive factors.

For completeness, at each step the error in the
next material increment is bounded by the trace
norm error so far times the norm of that step's
bounded bond difference. Transport by the next
isometry preserves trace distance. Thus for a
fixed number of steps the sum of projection errors
is $O(K^{-1/2})$ in trace norm and $O(s K^{-1/2})$
in the energy upper bound. A common $C'$ can be
taken independently of $K$: even without comparing
density matrices, the one-step energy upper cost
above the shifted incoming energy is at most
$s(\alpha\|T^*H_{\rm mat}'T-H_{\rm mat}\|+1)$
for sufficiently small $s$ and large $L$ at that
fixed $K$. Use (25) and induction. At fixed $K$
the one-step estimates are uniform by (11).
Take $K$ sufficiently large before choosing $s,L$,
or diagonalize as above. Telescoping the ideal
material increments now proves (24). This argument
never asks a projected intermediate vector to stay
in a prescribed cell pattern.

Finally if the ideal internal density is supported
in a target sector, the probability outside that
sector is $o(1)$. The sector projection commutes with
the final Hamiltonian. Its normalized component
therefore has excess above $E_{L+2q}$ at most
the old excess divided by $1-o(1)$. By (25) this
costs $o(s)$. Its internal trace error still vanishes.
One may discard passive registers when only an
energy bound is needed.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
