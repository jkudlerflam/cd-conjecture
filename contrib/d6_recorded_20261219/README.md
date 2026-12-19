# A recorded two-head return with six states and only nearest neighbours

## Claim and limitations

**[Proved, first data-dependent reduction on fixed rings.]**
The Hermitian, one-site translation-invariant nearest-neighbour
chain below has exactly six physical letters $0,1,A,B,P,Q$.
At small $t$ on each fixed ring its lowest subspace tends to
all-data words and cyclic concatenations
$$
                        APPB\,b_1\cdots b_d,\qquad d\ge1 .
$$
The $b_i$ are arbitrary bits and $d$ can vary by cell. The
first splitting is at order $t^{14}$. It includes the
[two-species return](../two_rail_turn_20261219/README.md)
with a **physical record**, far-end turns only and the
endpoint potentials specified below. The record is the
bit immediately after a virtual Q. The proof eliminates all
other mask sectors, with constants allowed to depend on
ring length. No sector restriction or enlarged cell as a
microscopic spin is used.

The [spacing and band proof](BAND.md) selects every fixed even
$n\ge 2$ at this first scale and proves free chiral
$c_L=c_R=n/2$ at sufficiently small fixed positive $g,\eta$.
The physical cell has $n+4$ sites. Run `python3 certify.py`
with [these packages](requirements.txt) for interval checks
through $n=16$, about two minutes locally.

Two [simpler schedules](HIERARCHY.md) give the same separated
return. In particular one extra transition and a local diagonal
correction suffice for penalties $t^{-2},2t^{-2}$ and first
data scale $t^2/4$. This schedule is preferable for the
coefficient hierarchy. The original version below introduces
the physical records with fewer terms.

**[Proved at fixed couplings]** [Physical marker order](ORDER.md)
holds on sufficiently long rings in all three schedules. In
particular the P indicator has a Bragg peak, incompatible sizes
have a positive cost and low momenta are replicated with an
exponentially small energy error.

The original construction has a stronger coefficient hierarchy and
more transition supports than the [other six-state trimer](../d6_trimer_20261218/README.md).
It uses two mobile species and obtains a quadratic return
for fixed nonzero readout strength, a different mechanism
from that chain. It also uses shorter interactions than
the [four-state recorded construction](../d4_range3_20261219/README.md).
This reduction alone does not establish a microscopic
interacting Virasoro central charge.

## Physical bond

Let $C=\{A,B\}$, $D=\{0,1\}$, and use cyclic counts $N$ of
letters, pairs or indicated sets. Assign the following
ordered pairs zero high penalty:
$$
  (D\cup C)(D\cup C\cup\{Q\}),\qquad AP,\ PP,\ PB,\ Q0,\ Q1 .
$$
The three pairs $QP,P0,P1$ have cost $t^{-12}$.
All eight other pairs have cost $t^{-36}$. Add
$$
\begin{split}
   &3(N_C-N_{AP}-N_{PB})+2 N_Q
      +\eta (N_{CC}+2N_{CQ})+\mu N_P,\\
 2\mu={}&1+t^6+t^8-(9/2+2\eta)t^{12}+(1+\nu)t^{14}.
\end{split}
$$
Use $0<\eta\le1/16$, $0<g\le1/12$, finite $\nu$, with
$t\downarrow0$. Split one-site energies equally between
incident bonds. For $b\in D$ write $\bar b=1-b$,
$\sigma_A(b)=(-1)^b,\ \sigma_B(b)=1$. Add these directed
matrix entries and their Hermitian conjugates on every bond:

| Input | Output | Coefficient |
|---|---|---:|
| $PP$ | $QP$ | $t^{-6}$ |
| $AP$ | $BQ$ | $t^{-3}$ |
| $PP$ | $P1$ | $t^{-2}$ |
| $PB$ | $0A$ | $t$ |
| $s b$ for $s\in C$ | $b s$ | $-\sigma_s(b)$ |
| $A b$ | $B\bar b$ | $g$ |
| $BA$ | $BB$ | $g$ |
| $AA$ | $BA$ | $ig$ |
| $0b$ | $1\bar b$ | $-i(-1)^b t^{14}g^4$ |

[Literal bond](model.py). There are 14 reversible supports,
28 directed off-diagonal matrix units, four nonzero onsite
costs and 19 nonzero diagonal two-site matrix units in this
unsimplified projector convention (11 high, two guard,
four $CC$, two $CQ$). There are four real controls
$t,\eta,g,\nu$ after scale fixing before the marker price is
selected. The last line is $-t^{14}g^4 X Y$ on data. Comparing
only entries that change both sites already gives a ratio
$t^{-17}/g^4$ from $AP\to BQ$ and the data term. Additive
constants, telescoping bond terms and an overall positive
scale cannot change this ratio.

## The return

Let $P_{\rm code}$ denote the subspace in the claim. The
[physical elimination](REDUCTION.md) gives the first
coefficient there in units of $t^{14}$, up to an error
$O_L(t)$:
$$
       \nu m+g^4 E_\beta-\mathcal S^\dagger K_\perp^{-1}\mathcal S,
              \qquad E_\beta=-\sum_{DD} X_jY_{j+1}.               \tag{1}
$$
Here $m$ counts $APPB$ blocks and $\mathcal S$ replaces one
such block in all possible ways by $AQ0A+BQ1B$. The inverse
is on the gapped complement inside the zero high penalty
space. The position of Q and its following bit cannot change
in this inverse. In particular the two species histories
return separately with equal weights. For at least two
markers the left and right emitted heads see different
intervals. Each moves along a tape of $d$ bits, with head
positions $0,\ldots,d$ counted from the left, and reads
without moving at the next bit.

* The left head starts at position $d$ against Q. Its
  diagonal is $4+2\eta$ there and $4+\eta$ at 0, otherwise
  4. At the far end 0 it turns by $gX_c$ next to the
  previous fixed B.
* The right head starts at position 0 after the record.
  Its diagonal is 4 except $4+\eta$ at $d$. At that far
  end it turns by $gY_c$ before the next fixed A.

Here one unit of the Q cost is assigned to each head.
$X_c,Y_c$ are Pauli matrices on the ordered species $A,B$.
These potentials are in addition to the same walks and
reads as in the table. There is no turn at the record or Q.
The empty-marker case has no source. With one marker use the
actual two-head inverse in (1) since the tapes then coincide.

## Checks

Run `python3 paths.py` here with NumPy, about two seconds.
The [direct computation](paths.py) enumerates high-space
paths of up to four moves contributing through degree 14
at spectral parameter zero, neglecting terms involving a
$t^{-36}$ denominator as justified in the proof. It checks
every output in the low space through degree seven and every
code output through degree 14. It includes the diagonal
energies, simultaneous virtual defects, zero or one marker,
unequal gaps, and cuts through a marker. All 372 tested input
columns at dyadic controls agree with the prediction to
absolute tolerance $10^{-12}$. [Output](paths.txt)

Derivation and tests by Codex (GPT-6), 2026-12-19. No
independent review.

The [full-space comparison](MATCHING.md) retains the quadratic
operator on every correct run. It gives the physical pressure,
ordered levels, centred trace and interval entropy in the
stated simultaneous limits. The spectral comparison follows
the actual readout even when that parameter varies.

The [uniform thermal](../uniform_pencil_20261219/README.md)
and [interval entropy](../uniform_pencil_20261219/ENTROPY.md)
bounds allow arbitrary variation within the small readout
window, including simultaneous merging of free crossings.
