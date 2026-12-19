# Physical spectral subspaces, spin states and translations

**[Proved, simultaneous limit.]** Use (12) of
[the matching comparison](MATCHING.md) for the original
five-state bond or [the variant with its original upper
penalties](MATCHED_VARIANT.md). Fix the spin parameters
and use compatible rings $L=b_0 J$ with $b_0=n+6$.
Use spin energy units $\delta_s=\omega t^4$ and set
$$
     \mu=C J\xi/t^4,\qquad
     X=\bigoplus_{b_0}(X_t-\min X_t),\qquad
     H_*=(H-Ja_t)/\delta_s-\min X_t .                          \tag{36}
$$
For the variant use its own $a_{\rm cell}$ and $X_{a,t,u}$
in this notation. Here $\min X_t$ denotes the ground energy of the finite spin ring.
The $b_0$ copies are the literal perfect
origins inside the physical Hilbert space, with orthogonal
projection $P$, and $Q=I-P$. Use a sufficiently large fixed
constant in $\mu$. All other constants may depend on the
fixed spin parameters. In particular $\mu\to0$ requires
changing the upper controls with ring size.

For $\mu$ sufficiently small, the following statements
hold for **the unrestricted physical ring**.

1. If $\Phi$ is the inclusion of the physical spectral subspace of
   $H_*$ through energy $E$ into the full space, with
   $0\le E\le E_*$ for some fixed $E_*>0$, then for any
   $r>0$
   $$
   \begin{aligned}
     \|Q\Phi\|&\le C\sqrt\mu,\\
     \|1_{(E+r,\infty)}(X)P\Phi\|
                              &\le C\mu(1+r^{-1}).             \tag{37}
   \end{aligned}
   $$
   The physical minimum lies in $[-\mu,\mu]$.
2. If $X$ has no levels in $[E-r,E+r]$ and $\mu/r$
   is sufficiently small, the physical and spin spectral
   subspaces through $E$ have the same dimension. There is
   a unitary $V$ from the former onto the latter, intertwining
   **exact physical translation** and satisfying, for
   $\Lambda$ the restriction of $H_*$,
   $$
          \|V-\Phi\|\le C(\sqrt\mu+\mu/r),\qquad
          \|XV-V\Lambda\|\le C\mu .                           \tag{38}
   $$
   The first norm uses the common physical embedding. In
   particular, on times $s$ in inverse spin energy units the
   evolved inclusions differ by at most
   $C(\sqrt\mu+\mu/r+|s|\mu)$.
3. For any fixed $K>0$ there is a cut $E\in[K/J,(K+1)/J]$
   with $r\ge c_K/J$. If $J^2\xi/t^4\to0$, the subspaces at
   this cut agree in norm up to $o(1)$, with spectra in each
   physical momentum agreeing up to $o(1/J)$ in spin units.
   In particular the evolution comparison holds for times
   $O(J)$, and compressed matrix elements of **any** bounded
   physical observable are approximated in norm using $V$,
   with error at most $2\|V-\Phi\|$ times its norm.

## A positive remainder controls the off-diagonal block

Write $U$ for the small-gate circuit of (12). Joining
the cut spin chains in each defective record to a full
ring, as in the proof of (15), gives
$$
         UH_*U^\dagger=X\oplus gI_Q-\mu I+R,\qquad
         R\ge0,\quad \|PRP\|\le2\mu,                           \tag{39}
$$
where $g>0$ is fixed, of order $1/t^4$. Here the entire
defect surplus can be left inside $R$. The spin compression
bound follows from (12), and the minimum claim follows by
the variational principle. Take $E_*\le g/4$ and $\mu<g/8$.
Let $Y=U\Phi$ and $Z=QY$. Then
$(X\oplus gI_Q+R)Y=Y(\Lambda+\mu)$.
Take a unit vector attaining $\|Z\|$ and pair this equation
with its image under $Z$. With $v$ the norm of this image
after applying $R^{1/2}$, this gives
$$
       (g-E-\mu)\|Z\|^2+v^2\le\sqrt{2\mu}\,v .
$$
Indeed $\|\Lambda+\mu\|\le E+\mu$ and
$\|R^{1/2}PY\|\le\sqrt{2\mu}$. Thus $\|Z\|\le C\sqrt\mu$.
Now take a unit vector attaining $\|R^{1/2}Z\|$ instead.
Discard the nonnegative $g$ term and use the bound just
found. This gives $v^2\le C\mu+\sqrt{2\mu}v$ for this
second vector. Consequently
$$
   \|R^{1/2}Y\|\le C\sqrt\mu,\qquad
   \|X P Y-PY\Lambda\|\le C\mu .                              \tag{40}
$$
No upper bound for $QRQ$ was used. This avoids multiplying
a leakage estimate by a diverging upper penalty.

Apply the spectral projection for $X>E+r$ to (40).
For self-adjoint $A>E+r$, $B\le E$ the equation
$AF-FB=G$ gives
$F=\int_0^\infty e^{-sA}G e^{sB}\,ds$, by differentiation.
Hence $\|F\|\le\|G\|/r$. This gives (37) for $Y$.

We can choose a global phase so $\|U-I\|\le C L\xi$.
Indeed (12) bounds the norm change for any one-site
Hermitian contraction by $C\xi$, by testing on all states.
Thus $U$ commutes up to $O(\xi)$ with every one-site
unitary. Twirl it successively by independent onsite
unitaries. The norm change at each step is bounded by
the original commutator estimate by contractivity and
commuting sites. The final operator is scalar and the
modulus of this scalar is within $C L\xi$ of one.
This proves the claim. Since $L\xi\le C\mu$, (37) follows
also in the original physical embedding. The rotation
circuit itself need not commute with translation.

## Matching the cut

Min–max in (39), using the perfect compression for the
opposite inequality, proves equality of dimensions at
the stated cut. Let $P_0=1_{[0,E]}(X)$ extended by zero on
$Q$. Put $W=P_0\Phi$. By (37) and the gap,
$\|(1-P_0)\Phi\|\le C(\sqrt\mu+\mu/r)$. By (40),
$\|XW-W\Lambda\|\le C\mu$ since replacing $Y$ by $\Phi$
after projecting to $P_0$ costs $O(\mu)$ and $XP_0$ is
bounded. The polar factor $V=W(W^\dagger W)^{-1/2}$ is
unitary between the two subspaces. Its distance to $W$
is at most $C\|(1-P_0)\Phi\|^2$. Also
$\|[W^\dagger W,\Lambda]\|\le C\mu$ by the residual bound,
and the same holds for the inverse square root by its
convergent binomial series around $I$, since
$\|I-W^\dagger W\|<1/2$ for the stated small errors.
This proves (38). Physical translation preserves both
subspaces, cyclically permuting the perfect origins with
a spin shift after $b_0$ steps. Thus $W$ and its polar
factor intertwine that translation exactly.

The time estimate follows by differentiating
$e^{isX}V e^{-is\Lambda}$. Finally the bounded spin trace
in the [proof of (15)](MATCHING.md#finite-levels-and-the-centred-trace)
bounds the number of levels through $(K+2)/J$ by a
constant depending on $K$. Subdividing the target interval
gives the required gap. The momentum statement follows
from (38) by min–max in each translation eigenspace.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.

Two applications are the [energy to find both measured
payload parities at one physical momentum](MEETING.md)
and [matrix elements of physical payload insertions](ODD.md).
