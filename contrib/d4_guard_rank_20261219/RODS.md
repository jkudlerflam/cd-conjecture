# A four-state trimer that moves without a residual contact cost

**[Proved, unrestricted successive limits at fixed length.]**
A nearest-neighbour four-state chain with one-site
translation invariance reduces to hopping hard rods
of exclusion length four. It has a freely variable
rod chemical potential and a rational cancellation
of the contact energy. No rod count or carrier pattern
is imposed. This construction studies the motion of
markers. It pins the intervening data and does not
produce growing central charge.

## Physical bond

Keep precisely the two data letters $0,1$ and two
carrier letters $A,B$. Use $C$ for either carrier,
$N_w$ for cyclic word counts and $X_D=|0\rangle\langle1|
+|1\rangle\langle0|$ extended by zero. Set
$G=67/119$ and take $D$ to be the projector on
$AB,BA,BB$. Define the bond map
$$
 T=t(|BB\rangle\langle0A|+|BA\rangle\langle A0|)
      -|AB\rangle\langle AA|
      +\epsilon(|AB\rangle\langle1A|+|BB\rangle\langle A1|).
$$
The full Hamiltonian on $L\ge5$ sites is
$$
 \begin{split}
 H={}&\sum_i[(\sqrt U I-T)^\dagger D(\sqrt U I-T)]_{i,i+1}
       +\tfrac14 N_C-\tfrac38 N_{AA}+G N_0\\
    &+\epsilon G\sum_i X_{D,i}
            +\epsilon^2\nu(N_C-N_{AA}).
 \end{split}
$$
Take $U\to\infty$, then $t\to\infty$, then
$\epsilon\downarrow0$ with real $\nu$ fixed.
All products inside the brackets are on a single
bond. Share site terms evenly. In these matrix units
there are seven reversible bond pairs (five from
$T$ and two more from its square), eight diagonal
bond entries, one site flip and three site prices
with A and B tied. There are four variable controls
$U,t,\epsilon,\nu$ after fixing units in this family.
The magnitude ratio of $0A\leftrightarrow BB$ to
$0A\leftrightarrow A1$ is $\sqrt U/\epsilon$.
Both change both sites so a gradient or constant
cannot suppress that hierarchy.
## Every zero layout

Use the [tied guard elimination](../d4_long_marker_20261219/TIED.md#the-simultaneous-minimum)
and its [guarded word space](../d4_long_marker_20261219/GUARDS.md#whole-finite-energy-operator).
The last two outputs in $T$ are finite when $t$ goes
to infinity, so the fast kernel is unchanged. There
are isolated carriers of either species and longer
runs of A with a 1 guard on each side, possibly shared.
At $\epsilon=0$ the square contributes $s_2=s_3=0$,
$s_k=1/4+(k-4)2/7$ for open runs of length $k\ge4$.
These costs are diagonal. Each such input has the
minimizing single-hole corrections within its own run.
The flanking ones make them independent of the rest
of the word. Their residual is orthogonal to all
fast columns by the tied calculation. Different
patterns have disjoint bulk outputs. The all-A
ring has square cost $2L/7$ since each cyclic hole
minimizes $|1+\lambda|^2/2+2|\lambda|^2/3$.

Including the prices, a singleton costs $1/4$, a dimer
$1/8$, a trimer zero, and a longer open run costs
$$
             E_k=1/8+(k-4)(2/7-1/8),\qquad k\ge4.
$$
The all-A ring costs $(2/7-1/8)L$. Each zero bit costs
$G$. Hence the entire zero space consists of trimers
$AAA$ separated by one or more 1's, including the
empty ring of 1's, with gap at least $1/8$.
Equivalently, the start sites of the trimers are
particles at mutual cyclic distance at least four.

## All second-order paths

In this space denote the trimer count by $M$, the
number of single-1 gaps by $Z$ and the adjacency
matrix of allowed one-site moves by $J$. The
compressed first-order operator vanishes. The old
square residual is zero on every such word and the
site flip leaves the zero space. The first splitting
in units of $\epsilon^2$ is
$$
           -GL+(\nu+5G-1/2)M-\tfrac14 J .                  \tag{1}
$$

To prove this, keep both the direct square and
the negative Schur term through the gapped states.
One weak end emission fills a 1 next to a trimer.
The complete carrier output there is either a four-run
or a seven-run, the latter precisely at a shared
guard. At fixed output pattern the weak columns have
only one or two consecutive B's on that run. The
[fast-column minimization](README.md#exact-tied-response)
therefore applies with all the other trimers unchanged.
No outputs from a different filled position in a
second run coincide. For the cross term with the old
square there is a unique unperturbed input on that
pattern with the affected carrier interval all A.
Indeed regularity fixes every nonsingleton run, and
the fast columns retain the exterior. The other runs
have zero old residual. This proves that the following
list exhausts the high patterns touched at first order.

* For a four-run the two possible weak columns each have
  coefficient one on the same coordinate with norm
  squared $1/4$. The old column on the four-run has
  coefficient $-1$. Its energy is $1/8$. Thus the
  combined coefficient is
  $1/4-(1/4)^2/(1/8)=-1/4$ for the diagonal and
  for either direction of the one-site hop. The
  two preimages are legal since at least one 1 remains
  outside the four-run at each end.
* For a seven-run the unique zero preimage has two
  trimers with their shared guard. Its two emissions
  land on edges 3 and 4, respectively $A1\to BB$
  and $1A\to AB$. In the hole calculation they
  enter coordinates 3 and 6. The BB target changes
  $\lambda_3$'s double-B mismatch and the AB target
  changes $\lambda_6$'s single-B mismatch.
  Their squared norms are $2/7,1/4$ with zero
  cross term. The old column has coefficient $-1$
  on each of these coordinates. With
  $E_7=17/28$ the net diagonal per such gap is
  $15/28-(15/28)^2/(17/28)=15/238$.

There are $2M-2Z$ four-run emissions counted from
the input, so the square and its returns together
give $-M/2+(67/119)Z-J/4$. The site flip can act on
exactly $L-5M+Z$ unguarded 1's by inclusion-exclusion.
Each flip costs $G$ and can only be erased at its
source. It cannot mix with a run expansion, which
creates no zero bit. This gives $-G(L-5M+Z)$ and
cancels the contact term. Finally the run price gives
$\nu M$. The finite-dimensional gapped Schur expansion
has remaining error $O_L(\epsilon^3)$ before rescaling.
Neither the fast limits nor this error claim a
fixed-coupling infinite-chain reduction.

## Check

Run `python3 rods.py 10` in this directory with the
standard library, about ten seconds on one CPU.
The [exact check](rods.py) enumerates every regular
word, subtracts the charged-edge means, tests the
entire fast Gram and unperturbed gap, and compares
all effective matrix entries to (1) on sizes 5–10.
[Counts](rods.txt).

Codex GPT-6, 2026-12-19. No independent review.
