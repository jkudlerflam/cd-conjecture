# A uniform bound for changing the prescribed list by one term

**[Proved.]** Use the arbitrary matrices and count hypotheses of
[(27)](RESERVOIR.md). If a single bounded term is inserted
anywhere in the cyclic list, with the same internal Hilbert space
and the physical circumference held fixed, then
$$
             |E(L,N+1,h')-E(L,N,h)|=o(\sqrt s).                \tag{30}
$$
A bounded number of changes in adjacent matrices of norm at
most $B$ is harmless by the operator norm. We first prove that
the error goes to zero with no rate. A second comparison then
improves that rate, using the error itself to set the bottom
energy of a packet estimate. This use of (27) avoids assuming
a grand-canonical minimum for a prescribed material array.

## The quantity to estimate

At fixed $s$ let $d(s)$ be the limiting supremum of the
absolute difference on the left of (30) over all lists and
insertions of norm bound $B$, with
$L\ge1/a,\ |N/L-1/2|\le w(s)+a$, as $a\downarrow0$.
The spaces may also vary. Changes of finitely many sites or
counts preserve this limiting density convention. We will
show
$$
    d(s)=o(1),\qquad
    d(s)\le o(\sqrt s)+C d(s)^2 .                              \tag{31}
$$

Use the same anchored operation [(12)](CUT.md) with $D$
fixed large, either sign and the identity on the internal
space, to change to the prescribed list at length
$L+2\epsilon$. The initial vector is an exact ground state
of its own list. First, the averaged norm squared tends to
one. Indeed the fixed-count cut formula of
[PALM](../tagged_vacancy_20261218/PALM.md) applies in any
joint local limit at density $1/2$. The uniform factorial
tails from (27) justify convergence of the summed expressions
with finitely many cut ranks by truncation of the finitely
many gaps involved. Thus the proof of [(18)](OUTPUT.md)
applies directly, with no quantitative rate required.
All degree estimates use only these same gap moments.

The interaction cost in this comparison, without any
centering, is $O_D(s\log(2/s))$. To see this take $a=0$
in the **bounds** of [(21)](INTERACTION.md), with $V_I$
in place of $Z_I$. They follow directly from the pointwise
bound $B|I|$ on internal matrices in each charge configuration,
and the degree sums of [CUT](CUT.md). The exact exterior
identity (22) still holds. The comparison on each dyadic
interval thus costs $O(1)$ before multiplying by $s$, and
there are $O_D(\log(2/s))$ intervals up to the physical
truncation $R=\lceil s^{-4}\rceil$. The bounded part costs
$O_D(1)$ before that multiplication.

## First kinetic estimate

Use (15)–(16) of [KINETIC](KINETIC.md), bounding the entire
left side of the matrix element including the creator in
norm by a constant. This only uses gap moments, finite degree
sums and the CAR. In particular no annihilator has to commute
through the moving rank on the left for the present bound.
The resulting kinetic error after subtraction of
$-4\epsilon/\pi$ is bounded in absolute value by
$$
          C_D\sum_{\delta\ {\rm dyadic}}\delta^2 b_\delta
                         +o(s),                               \tag{32}
$$
where $b_\delta$ is the incoming rank seminorm of
[LINEAR](LINEAR.md). The suprema include both species.
The weight follows by summing the other scale in (8).
Use the trivial constant bound on all scales where a
packet estimate is unavailable. As in the finite-chart
argument after (13), take the infinite-volume upper limit
first, using finite packet sums and then uniform tails.

At every fixed positive scale $b_\delta\to0$: this is
[(7) of RANK](../tagged_vacancy_20261218/RANK.md) at the
limiting density. The same factorial bounds justify cut
limits, and the test packets are precompact in $\ell^2$
by the derivative bounds, with continuous seminorm estimates
by rank bandwidth. Thus (32) tends to zero. Normalize and
use the incoming eigenvector equation. We have proved the
upper energy comparison with shift $-4\epsilon/\pi$ up
to $o(1)$. Use (27) on the new list to remove the length
change, then apply the same argument in reverse. This gives
the first assertion of (31).

## A packet estimate above the uncertain chemical potential

Put $\Delta=C_*(s^{2/3}+d(s))$, with $C_*$ a sufficiently
large fixed number. For $\delta\ge\Delta$, the moving-window
proof of [PACKETS](../vacancy_excess_20261218/PACKETS.md)
and the output compression argument of [LINEAR](LINEAR.md)
give
$$
                  b_\delta\le C s/\delta^2+o_L(1).             \tag{33}
$$
Here are the changes needed to those arguments.

* At the test label, insert a zero matrix or delete the
  matrix there to form the target array for the field.
  Use the identity internal map. The local CAR chart and
  taper are unchanged. The difference of interactions on a
  packet of physical radius $r$ involves at most $C(1+r)$
  matrices near the cut and the test label when the two
  ranks agree up to a bounded shift. For a taper of width
  $n=\lceil A/\delta\rceil$ the bound is $C(1+n+r)$.
  Thus the uncentered commutator estimates of those proofs
  apply by the shared norm bound and gap moments.
* The target Hamiltonian satisfies $H'-E\ge-d(s)-s$
  for large enough $L$ by the definition of the limiting
  supremum. This holds for either sign and uniformly over
  labels. Its imaginary-time factor therefore costs at most
  $\exp(u(d(s)+s))$, absorbed by the decay
  $\exp(-c u\delta/2)$ with $C_*$ large. The window
  inequality is $E_\delta\le C E_\delta/(n\delta)
  +C s n/\delta+o_L(1)$, where $E_\delta$ here denotes
  the averaged seminorm. Fix $A$ sufficiently large.
* Compression at a long output gap still gives
  $H'-E\ge cK_0-d(s)-s$ by the fixed-count argument in
  (27). With $K_0$ fixed large, the absorption in the
  single-rank estimate goes through. The extra error
  $Cs/\delta$ is covered by (33). At fixed $s$ all
  relevant shells above $\Delta$ have arbitrarily small
  chart errors for sufficiently large rings.

It follows that (32) is at most
$C_D(\Delta^2+s\log(2/s))+o(s)$ in the volume limit, by
the trivial bound on smaller scales. The normalization
stays bounded below. Compare with the inserted list and
then use (27) to return to the original circumference,
in both directions as before. This proves (31), since
$s\log(2/s)=o(\sqrt s)$. Absorb $C d(s)^2$ for small
$s$ to obtain (30).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
