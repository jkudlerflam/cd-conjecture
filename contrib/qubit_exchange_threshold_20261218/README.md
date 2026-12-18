# Exact many-particle exchange threshold in the period-four word model

## Result and assumptions

**[Proved]** In the $q=1$, $m=4$ constrained model with **both**
derived long exchange moves from the
[many-body study](../qubit_midrange_labels_20261211/manybody/MANYBODY.md),
at its zero reference chemical potential after adding $2tN$,
$$
             |J_c|/t=\sqrt{8/3}.
$$
This is the exact grand-canonical binding threshold and the
thermodynamic threshold for **every** fixed density
$0<\nu<1/4$ on rings $4\mid L$. In fact:

* Up to and including the threshold the Hamiltonian is
  nonnegative in every particle sector. Below it the zero
  states are exactly the single-residue ferromagnetic sectors
  and the vacuum.
* Above it the lowest energy divided by $L$ has strictly
  negative limsup for $N/L\to\nu$. Already a sector with
  just **one** adjacent-residue minority particle has
  negative energy for all sufficiently large rings.

Thus the large finite-size thresholds at $\nu=1/8$ do not
survive at infinite volume. The upper bounds allow spatial
separation. They do not identify a homogeneous phase or
assign a Virasoro charge. This is an effective word Hamiltonian
on a constrained qubit basis with an independently varied
exchange, **not** an assertion that such $J$ is available
at leading order in a microscopic nearest-neighbour qubit bond.

## All-sector lower bound

Occupations have cyclic gaps at least four. Use the
[graph decomposition](../qubit_graph_20261218/POTENTIAL.md)
of the zero-slope leading resonance, in units $t=1$.
It consists of the nonnegative four-step hopping Laplacian
plus a cost per consecutive gap
$$
    W(5)=16/3,\quad W(6)=20/3,\quad W(7)=2 ,
$$
zero otherwise. Equivalently the diagonal before removing
the Laplacian is $2N-2n_4+(10/3)n_5+(14/3)n_6$
where $n_d$ counts gaps of length $d$. Each gap shorter
than eight blocks two directed hops. The exchange acts
on a consecutive pair $(x,x+5)$ with amplitude $-J$
to $(x+1,x+8)$ or $(x-3,x+4)$, keeping only allowed
destinations and including the adjoints. Take sufficiently
long rings to avoid any self-overlap.

For every allowed exchange from configuration $A$ to $B$,
charge half of $W(5)$ to its initial marked gap and half
of $W(7)$ to the final one. Each marked gap has at most
two such uses. The resulting two by two form has diagonal
$8/3,1$ and off-diagonal of modulus $|J|$, hence is
positive semidefinite for $|J|\le\sqrt{8/3}$. This proof
applies equally to complex $J$. Below threshold it leaves
a fraction $1-|J|/\sqrt{8/3}$ of the full contact costs.

A zero vector below threshold must be constant along every
hop and vanish at every unlike contact. Any nonmultiple gap
can be shortened repeatedly by moving its right endpoint
back four until it reaches 5, 6 or 7. The next gap only
increases. Thus every configuration with mixed residues
has zero amplitude. On one residue, ordinary nearest-site
exclusion connects all fixed populations, giving precisely
the uniform vector there.

## A negative packet in the vacuum

For $|J|>\sqrt{8/3}$ choose amplitudes $a,b$ so that
$$
 (16/3)|a|^2+2|b|^2-4\operatorname{Re}(J a\bar b)<0.
$$
On the line use two particles, the left at $x=0\bmod 4$
and separation $5+4j$, or the left at $x=1\bmod4$
and separation $7+4j$, $j\ge0$. Give them amplitudes
$a f_j,b f_j$ respectively, $f_j=(1-j/M)_+$.
These pairs always contain one residue-0 and one residue-1
particle. Both forward exchanges are present at $j=0$.
Per four-site translation in the interior, the contact
and exchange cost is the displayed negative value.
The Laplacian cost is
$2(|a|^2+|b|^2)\sum_{j\ge0}|f_{j+1}-f_j|^2=O(M^{-1})$.
Choose $M$ fixed and sufficiently large. Truncate the
left-end coordinate to a long interval of four-site cells.
The boundary error is bounded independently of its length
at this fixed $M$, because move lengths are bounded.
After normalization this gives a fixed finite packet of
energy $-\delta<0$, including the diagonal cost of all
moves out of its support.

## Fixed particle density

Use empty buffers longer than the interaction and move
ranges between packets and around the remaining segment.
For $N/L\to\nu\in(0,1/4)$ one can fit $\lfloor cL\rfloor$
copies with the remaining $N-2\lfloor cL\rfloor$ particles
in a contiguous residue-0 crystal. Indeed choose $c>0$
small compared with both $\nu$ and the available fraction
$1-4\nu$ divided by the packet length including buffers.
The crystal costs at most two in these units. All expectation
values add exactly because of the buffers. This proves the
strict negative upper energy density.

For a single minority use one negative packet. In the
remaining long segment assign the $n=N-2$ majority particles
the product amplitude $\prod_{i\in S}g_i$ on the residue-0
lattice. Take $0\le g_i\le1$ with a plateau of at least
$n+c'L$ ones, tapering to zero at both ends in steps
$O(1/L)$, possible for a fixed $c'>0$ since $\nu<1/4$.
Extend the weights by zero. Let
$Z_n=\sum_{|S|=n}\prod_{i\in S}g_i^2$. Counting one added
plateau site gives $n Z_n\ge (c'L+1) Z_{n-1}$.
The normalized energy of this segment is at most
$$
   (Z_{n-1}/Z_n)\sum_i |g_i-g_{i+1}|^2=O(1/L).
$$
Indeed each hop difference factors into this gradient times
the common spectator product. There are no unlike contacts.
The buffers again separate the expectations, giving total
energy at most $-\delta+O(1/L)$. The all-sector lower bound
and these upper trials settle the two threshold definitions.

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Analytic proof. The earlier project
calculated the two-body threshold and reported finite-size
sector estimates. The new steps are the all-population
contact allocation and fixed-density trials. No independent
review is claimed.

Run `python3 packet.py` here (standard library, under a second).
The exact trial at $J/t=17/10$ uses $M=40$ and 800 translation
cells. Direct use of the original diagonal gives energy
$-553709/258373800$ in units of $t$.
