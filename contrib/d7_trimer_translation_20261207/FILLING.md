# A low-energy momentum in the unrestricted seven-state chain

December 7, 2026. **[Proved.]** Fix $n$ and seven-state trimer controls
for which the scalar selection constants $\nu,\kappa$ are positive.
Use the microscopic schedule in the [bond definition](../d7_wall_compression_20261207/TRIMER.md).
For every sufficiently small fixed $t>0$, on all sufficiently long
compatible periodic rings, **every absolute ground sector has material
filling bounded away from both zero and one**, uniformly in ring length.
A different momentum sector, separated in momentum by a positive
size-independent amount, has energy at most $O_n(t^{28}/L)$ above the
absolute ground energy. The result allows the physical imaginary data
exchange in the [packet energy comparison](../d7_fixed_coupling_20261207/ENERGY.md).

The conclusion allows exact ground-state degeneracy and gapless
excitations. Establishing the target filling $3/(n+3)$, a nonzero
fundamental Bragg peak, or unbounded central charge requires
additional information.

## Keeping the positive energy of a material-only region

Write $C$ for the four heads, $s$ for an ordinary head, and $d$ for
either data letter. A material site is a head or $W$. Let $N_d=L-M$.
Counts such as $N_{WWd}$ are diagonal operators summed over physical
positions. The roles of $h,U,g,\lambda,\tau$ are as in the trimer
Hamiltonian. Set

$$
 U_1=U-2|h|,\quad z=1-2|h|/U,\quad
 \alpha=4h^2/U_1,\quad
 \epsilon=\frac{8}{|h|z},\qquad A=\frac{16}{z^2(2-\alpha)}.
$$

Here $U_1>0$ and $0<\alpha<1$ at small $t$. Write
$d_-=\max(e,0)+|\chi|$ for a physical data field $-e\tau g^2$ and
imaginary exchange $i\chi\tau g^2$. On the whole physical Hilbert
space for $L\ge4$,

$$
 H\ \ge\ (3/4-|g|)N_C+(\nu-\epsilon)\tau N_W
        -A\tau N_{WWWd}-d_-\tau g^2 N_d .                         \tag{1}
$$

For the bridge $sW\leftrightarrow Ws$ on sites $j,j+1$, first condition
on site $j+2$ being material. Each input $sW$ costs a high penalty on
bond $j$. In the output the ordinary head lies immediately before a
material site, so bond $j+1$ costs a high penalty as well. Bound this
bridge below by $-|h|$ times its two endpoint projectors. Each high
bond can be charged at most twice, once in each role. This leaves at
least $U_1$ on each original high bond.

When $j+2$ is data, reserve $\alpha U_1$ on the input $sWd$.
Completing a square bounds the remaining bridge from below by
$-h^2/(\alpha U_1)$ times the $Wsd$ projector. Over all positions and
species this costs at most $N_C/4$.

For a signed port output $X_s\bar s$ assign the entire remaining
penalty on its head-head bond. It gives $U_1$. Its outgoing bond,
starting at $\bar s$, gives another $U_1$ when the next site is
material, except that it supplies $(1-\alpha)U_1$ when the next two
sites are $Wd$. When the next site is data it supplies zero. Across
the ring the first assignments start at an express head and the
second at an ordinary head. Each bond is assigned at most once in
each word. The conditions to the right of the two-site port commute
with it. Completing the square against its two orthogonal signed
outputs gives a total lower bound

$$
 -\frac{\lambda^2}{U_1}
       \left(N_{WW}+N_{WWd}+\frac{\alpha}{2-\alpha}N_{WWWd}\right).
$$

The penultimate $W$ in each $WWd$ is followed by a final $W$ whose
outgoing bond is $Wd$. Accordingly $N_{WW}+N_{WWd}\le N_W$. Adding
the on-site wall energy leaves at least $(\nu-\epsilon)\tau N_W$
because $\lambda^2(1/U_1-1/U)=\epsilon\tau$. The leftover coefficient
of $N_{WWWd}$ is $A\tau$. The mass, walks, switches and conversion give
at least $(1-|g|)N_C$ before paying the bridge cost. The two data
controls together cost at most $d_-\tau g^2 N_d$. This proves (1).

## Combining the word bound with the packet energy

At the fixed controls the packet trial has
$E_0\le-\kappa\tau L/2$ on all sufficiently long compatible rings.
Take $t$ sufficiently small that $|g|<3/4$,
$\epsilon<\nu$ and $d_- g^2\le\kappa/4$. These conditions are
independent of $L$. For any ground state, (1) implies

$$
 \langle N_{WWWd}\rangle /L\ge \eta=\kappa/(4A)>0,
 \qquad
 \langle N_C\rangle/L\le \frac{A+d_-g^2}{3/4-|g|}\,\tau .
$$

Every motif consumes a distinct data site and three distinct markers.
The three-marker suffixes before different data sites cannot overlap.
Thus $N_d\ge N_{WWWd}$ and $N_W\ge 3N_{WWWd}$. In every simultaneous
ground eigenstate of translation and material charge,

$$
                3\eta\le M/L\le1-\eta .                          \tag{2}
$$

Insert the carrier estimate into the exact opposite-twist identity
of the [momentum argument](README.md). From any such ground momentum
$P$ there is a state in each sector $P\pm2\pi M/L$ with excess energy
at most

$$
 \frac{8\pi^2}{L}\frac{A+d_-g^2}{3/4-|g|}\,\tau .
$$

The two signs can represent the same sector. Each is separated from
$P$ modulo $2\pi$ by at least $2\pi\eta$. Here $\tau=t^{28}/4$, and
the energy is compared to the unrestricted microscopic bottom at the
same fixed couplings. The constants can deteriorate rapidly with $n$.
This rules out a unique periodic-ring ground state with a uniform
excitation gap along these lengths. A gapped translation-broken phase
with a collapsing multiple-vacuum splitting and a translation-invariant
critical liquid both remain possible.

The original scalar bounds choose finite $D,w$ for each $n$. The
packet comparison uses the same two-head Green function and chemical
potential. The coordinator derived (1)–(2). The seven-state research lead
and a separate auditor checked the bridge and port allocations, the word
injection and both constants. The standard-library word checker verifies
all 256 occupancy contexts and 5,376 cyclic words of lengths four through
six. A direct run takes less than one second. [Checker](allocation.py) ·
[Output](allocations.json)
