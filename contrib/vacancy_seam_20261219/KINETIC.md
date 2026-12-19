# The anchored change has vanishing excess kinetic cost

**[Proved.]** Use the finite map $\mathcal U$ of
[(12)](CUT.md), either sign $\epsilon$, including
the origin register. Let $H_0,H'_0$ denote the
unit hopping operators on the incoming and outgoing
labelled covers, and $\Psi$ any vector as in (11).
Then uniformly over the input vectors and tested ranks
$$
 \lim_{D\to\infty}\limsup_{s\downarrow0}\limsup_{L\to\infty}
 \frac1s\left|
 \langle\mathcal U\Psi,
     (H'_0\mathcal U-\mathcal U H_0+\epsilon(4/\pi)\mathcal U)\Psi
                                                    \rangle\right|=0.
                                                                    \tag{14}
$$
An internal isometry held fixed across the choices
of the physical cut drops out. No bound on the norm
of the extensive hopping operator is used.

## Hops of the anchor

Differentiate (12) by the hopping. Apart from
$Q_x(H'_0 K_x-K_x H_0+\epsilon(4/\pi)K_x)$ one gets
$[H'_0,Q_x]K_x$. Since the $Q_x$ use successive
position pairs for the same particle, every interior
boundary gives
$$
     Q_{x+2}H'_0 Q_x(K_x-K_{x+2})
         +Q_x H'_0 Q_{x+2}(K_{x+2}-K_x).
$$
Each compressed hop has norm at most one and needs
only the two sites at this boundary and the rank
there. The two outer boundaries cost $o_L(1)$ by
the origin average: at fixed $s,D$ only finitely
many input labels and positions can give such a row,
by locality of the truncated map. A fixed label is
at a specified enumerated site for one of the $L$
origins. Thus the endpoint squared norms go to
zero, independently of the incoming state. The
full norm of $\mathcal U\Psi$ is bounded by the rank
estimate of (12) and disjoint output rows.

By orthogonality of the $Q_x$ and the finite-chart
justification after (13), we need only estimate sums
of the form
$$
    \sum_x\langle K_{x+q}\Psi,\,
             L_x d(f_x)^* M_x d(g_x)\Psi\rangle .              \tag{15}
$$
Here $q=0,2$ with relabelling of adjacent terms as
needed, $L_x$ is a position projector or a compressed
hop at $y=x-D$ within a fixed offset, and $M_x$
is the middle map in (8) or its adjoint. For the
reverse kinetic commutator use the negative adjoint,
and for the reverse displacement just the adjoint.
Thus the right field is always an annihilator of a
particle or a hole relative to the free sea. The
packet weights are symmetric in their scale bounds.
Keep the origin averaging convention of (12).

## The two ends of (15)

Write $\delta,\delta'$ for the scales of $f,g$.
On the right, the rank-summed norm after selecting
the required ranks at $y$ is bounded by
$$
                 C\min\{1,(1+D\delta')^{12} b_{\delta'}\}.     \tag{16}
$$
Indeed move the rank restriction back through
the middle map by bandwidth, paying at most a
square root of the number of possible ranks, summable
by the degree sums. The bare map does not change
the count at $y$. On a packet centred at $x$ the
change of origin to $y$ multiplies its Fourier
symbol by a phase of frequency $D$. The first
twelve scaled derivative bounds cost at most
$C(1+D\delta')^{12}$ by the product rule. Apply
[(4)](LINEAR.md), or use the trivial CAR estimate
and bounded gap moments with no derivative loss.
Chart truncations relative to $y$ after translation
have vanishing additional error in the large-ring
limit for each fixed packet. For shells below
$s^{2/3}$ always use the trivial estimate. They can
also be discarded before chart approximation at a
cost $O(s^{4/3})$ in comparable weights and smaller
off scale. The estimates allow bounded rank shifts.

Commute $d(f_x)^*$ through $L_x$. The commutator
contributes at most (16) times
$$
                          C_b(1+D\delta)^{-b}                  \tag{17}
$$
for every preassigned fixed $b$. In the open chart
a field supported strictly to the right of the tested
sites commutes with both the position test and the
selected hop. The rank of the tested particle is
counted from the left. On the remaining sites the
packet norm is bounded by (17) by Fourier tail decay.
In either order of this commutator retain the rank
test at $y$ enlarged by a bounded number of ranks,
since one field changes the count by at most one.
Apply Cauchy–Schwarz in $x$ and the degree-sum
bounds also to the left vector. All intermediate
rank tests here use the chart counts on the
corresponding rows.

In the term with the creator moved to the left,
the left vector becomes $d(f_x)K_{x+q}\Psi$.
After the required rank restriction its summed
norm is bounded, and for every fixed $\delta,D$
tends to zero. Indeed replace $K_{x+q}$ by the
full insertion or deletion at cost $O(1/R)$ in the
rank-summed norm by the degree estimates.
On the full insertion commute the annihilator to
the right, transforming its packet by $V_{x+q}^*$.
This is exact since the absent positive and filled
negative orbitals are annihilated in the appropriate
sense. On deletion transform by $V_{x+q}$, by the
adjoint intertwining identity. These are still
annihilation packets in the same band. For fixed
$\delta,D$ their rank-summed norms tend to zero by
the packet estimates and the decomposition at the
start of [the Fock proof](FOCK.md#kernel-estimates-needed-below).
One can first keep finitely many scales, then discard
the uniform tail in packet norm. The rank estimate
on $K_{x+q}$ or its full version uses only bounded
degree sums. This proves the assertion uniformly
over the prescribed packet shapes.

## The order of limits

For fixed $D$, (16) times the weights in (8) sums
to $O_D(s)$ by (5). After division by $s$, the
tail as either scale goes to zero has vanishing
limsup. Indeed on comparable scales this is the
second line of (5). On other pairs take exponent
40 in (8), sum in $\delta$, and use the same
bound for $\delta'$. Thus in the term with the
creator on the left its extra vanishing factor at
fixed scales gives $o_D(s)$.

For the commutator term take $b=30$ in (17).
On comparable pairs the ratio
$(1+D\delta')^{12}/(1+D\delta)^{30}$ is bounded
independently of $D$. On arbitrary pairs it is at
most $C\delta^{-12}$, absorbed by the exponent 40.
This gives the very same vanishing scaled tails
**uniformly** in $D$ for this term. On every fixed
pair the ratio tends to zero as $D\to\infty$,
and $b_{\delta'}/s$ stays bounded there in the
preceding limits by (4). This proves (14).
The argument uses the incoming estimate only.
It never assumes that the outgoing trial minimizes
the new Hamiltonian.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
