# Local carrier estimate for the six-state trimer

## Claim

**[Proved]** Use the [six-state bond](../d6_trimer_20261218/README.md)
at fixed finite controls and sufficiently small $t$.
For a state on a ring let $E$ be its **total** energy
above the true ring minimum. Write $N_I$ for carriers in
an interval and $M_I$ for adjacent carrier pairs wholly
inside it. With the [local rotation](../d6_uniform_20261218/README.md)
$\widetilde H=e^S H e^{-S}$, the rotated state satisfies
$$
     \langle N_I+U M_I\rangle_{\rm rot}
               \le C(E+t^{27}|I|),\qquad U=t^{-13}.             \tag{1}
$$
Consequently in the physical state
$$
     \langle N_I\rangle_{\rm phys}\le C(E+t^{20}|I|).            \tag{2}
$$
In particular the [marker localization estimate](README.md)
holds for the **physical material indicator**
$1_{\{W,A,B,X\}}$ at $\tau=h^2 t^{20}$ with $\eta=O(1)$.
Constants are independent of length. The base-scale defect
cost is a separate question.

## Local form of the rotated interaction

Use the notation and estimates of the
[rotation proof](../d6_uniform_20261218/README.md).
All interaction bounds there can be taken with a common
positive exponential weight after decreasing the exponent.
For the exact Taylor tail, the norm
$\|F\|_\mu=\sup_i\sum_{X\ni i} e^{\mu |X|}\|F_X\|$
on intervals satisfies
$$
 \|[F,G]\|_{\mu'}\le
          \frac{C}{\mu-\mu'}\,\|F\|_\mu\|G\|_\mu
 \qquad(0<\mu'<\mu).
$$
Indeed sum over intersecting intervals, using each possible
intersection site of the one containing the anchor. Absorb
its length in the weight loss. Dividing half the original
exponent into $j$ equal losses for $j$ commutators bounds
the Taylor coefficient by
$(Cj\|S\|_\mu)^j/j!$ times the initial norm.
Since $\|S\|_\mu=O(t^{10})$, the omitted tail in the rotation
proof has **interaction** norm $O(t^{27})$.

The rotated Hamiltonian splits into $H_0$, the neutral
extension $K$ of local norm $O(t^7)$ in that proof, and a
remainder. $K$ is the sum of the local neutral compressions
of $W_0+R_2^{(0)}$, each extended by zero on inputs with
a carrier in its support. For any $\lambda>0$, any collection
of remainder terms meeting $I$ has absolute expectation
bounded by
$$
  \lambda\sum_{d\ge0}e^{-c d} F(I^{+d})
            +C_\lambda t^{27}|I|,\quad
       F(J)=\langle N_J+U M_J\rangle_{\rm rot},                  \tag{3}
$$
where $I^{+d}$ is enlarged by $d$ sites on each side up to
the whole ring. Take $t$ small after choosing $\lambda$.
To see this, use the localized pieces in that proof.

* Number-preserving terms left after the neutral compression
  vanish on both sides of the local neutral projector, costing
  $O(t^7)$ times the local carrier count.
* For $D'$ both the local input carrier and the large part's
  output adjacent pair are required. The coefficient relative
  to the two weighted counts is $O(t^{-3}/\sqrt U)=O(t^{7/2})$.
  Its small part costs $O(t^4)$ times the carrier count.
* A four-creation term of order $t^7$ has an adjacent pair on
  output except for a part of order $t^{14}$. Use Cauchy--Schwarz
  with a small multiple of $U M_X$ in the first case, or of
  $N_X$ in the second. The residual costs per site are
  $O_\lambda(t^{14}/U+t^{28})$. The remaining order-$t^{17}$
  number-changing terms work the same way with $N_X$,
  costing $O_\lambda(t^{34})$. Adjoints use the same bounds.

Here each application of the scalar squared inequality keeps
the exponential envelope as an overall multiplier. Summing
by support lengths, with the polynomial incidence factors
absorbed into the exponent, gives (3). This bound applies
in any state, with its own $F$.

## A local variational replacement

On each site of $I$ apply the quantum channel with Kraus
operators $P_{\rm neutral}$ and $|0\rangle\langle c|$ for
$c=A,B,X$. It removes carriers and is the identity on
neutral density matrices. Let primes denote the new state.
Then $F'(J)\le F(J)$ for every $J$, and terms disjoint from
$I$ do not change. For a term of $K$, the part of the
channel with no carrier in its intersection with $I$
preserves the old expectation exactly, since the term was
already compressed there. The extra cost is bounded by its
norm times the probability of a removed carrier there.
Thus $K$ changes by at most $Ct^7 F(I)$.

For the unrotated carrier Hamiltonian $H_0$ (without emission,
marker costs and weak data exchange) we have
$$
      \langle H_0\rangle-\langle H_0\rangle'
       \ \ge\ c_0 F(I)-C\big(F(I^{+1})-F(I)\big).               \tag{4}
$$
Here and below put the whole onsite cost at each site.
The internal interaction on $I$ costs at least $c_0 N_I+U M_I$
by the carrier squares, which work on open intervals as well.
For clarity, in bounding the cut bonds keep the same walk
row-sum allowances as for interior sites. On each incident
side of a carrier, a data walk or a B contact costs at most
$R$ for B or X, or $w$ for A. The switch plus the unit
counterterm and the $D$ penalty on $WX$ are nonnegative
before the bridge allowance. Using half of $D$ for bridges
costs at most one further unit on $WA$ and $O(h^2/D)$
per carrier. The conversion costs at most $t$ on its A or B.
These estimates on **all bonds touching** $I$ still leave
a fixed positive part of each inside onsite energy, as
$a=4$, $w\le1$. They charge at most a constant per
outside carrier at the two cuts.

After replacement there are no internal carrier costs.
On a cut, contributions with the inner endpoint originally
neutral and still neutral on both sides are unchanged, so
one must also account for any large positive terms common
to the two expectations. In particular when an outside X
or A has an inner W neighbor, the $WX,WA,AW$ diagonal and
the switch with that fixed W cancel **exactly** in the
difference. The bridge coupling such a high state to an
inside carrier needs an extra estimate, supplied below.

On the cuts alone bound each bridge directly by a small
fixed fraction of the inside carrier count and $C_h$ times
the outside count. This works because it moves a carrier
from one side to the other with **bounded** amplitude at
fixed $h$. It requires none of the large common diagonal.
The switch acting on an inside carrier retains its full
positive square there. A cut walk has zero new expectation
and is charged by the preceding row estimate. A new
conversion next to a reset site costs at most $t$ times
the outside count. These observations prove (4) with the
unchanged cut terms subtracted before applying the bounds.

The original excess $E$ is at least the expectation drop
under this channel by the variational principle. Apply
(3) on both sides and absorb the $K$ cost to get
$$
 c_1 F(I)\le E+C(F(I^{+1})-F(I))
           +2\lambda\sum_{d\ge0}e^{-cd} F(I^{+d})
           +C_\lambda t^{27}|I|.
$$
Sum over $I^{+s}$ with weights $z^s$, $0<z<1$ near one.
The shell term costs at most $C(z^{-1}-1)$ times the
weighted sum of $F$, and the convolution costs at most
$2\lambda/(1-e^{-c}/z)$ times it. Choose $z$ sufficiently
close to one, then $\lambda$ small enough to absorb both.
Since $|I^{+s}|\le |I|+2s$, this proves (1).

## Physical measurements

For the carrier projector at site $i$, conjugating by the
rotation changes it in norm by at most $Ct^{10}$ by the
commutator integral. Applying both projectors to a vector
and squaring the triangle inequality gives (2) from (1).
Only carrier walks across data change the material indicator
in the literal bond. These are of bounded norm and have
a carrier on the bond on both input and output. The same
localization calculation as in the [criterion](README.md)
therefore gives an absolute error at most
$$
 C(B/R_0')^2\langle N_{I^{+1}}\rangle_{\rm phys}
       \le C(B/R_0')^2(E+t^{20}R_0')
$$
on intervals of length $R_0'$ for Lipschitz constant $B/R_0'$.
This implies (1) of the criterion with a length-independent
$\eta$. No assumption on global carrier density is used.

## Provenance

Codex (GPT-6), 2026-12-18. Analytic refinement of the uniform
rotation estimate. The carrier density and localization results
alone do not prove a marker Bragg peak.
