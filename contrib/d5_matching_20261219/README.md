# Matching two record bits across a dimer on five states

## Claim

**[Proved, fixed-ring reductions.]** A one-site translation-invariant
Hermitian nearest-neighbor interaction on the five physical letters
$0,1,B,A,W$ has the following limiting word space, with no sector
condition. There must be a data bit. Between data bits the only
nonempty runs are

* singleton $B$ or $A$ with arbitrary adjacent bits,
* $BA$ with **equal** exterior bits, $0BA0$ or $1BA1$,
* $BBAA$ with **ordered** exterior bits, $0BBAA1$.

Bits can be shared. All-data words survive. This implements a
four-site equality test by a physical bond. The isolated two-state
head is blind to the bits at this stage.

This is a different constraint from the [five-state marker
bond](../d5_bond_marker_20261219/README.md). That bond allows
independent dimer records and rules out $B d A$ for each bit $d$.
Here $B d A$ is allowed, so a generic hopping term could split a
dimer. No spacing or central charge follows from the constraint
alone. A [modified bond](WALK.md) now prevents splitting
under ordinary hops. A [trimer correction](CONTACT.md)
allows a rank-one read or the full read on dimers only.
[Four-letter returns](TURNS.md) give record-controlled far
turns with a common asymmetric profile in the latter case. The motivation is to store a perfectly correlated pair
of species without additional physical letters for either record.

## Physical interaction

Take a periodic ring of length at least four. All rows below are
summed over translates. Let $N_p$ count oriented patterns, $D$
be the data letters, $C=(B,A)$ in that order and
$d_0=1,d_1=4,d_A=d_B=1/2$. Set
$$
 H=U\left[N_{AB}+\sum_{x\in D\cup C} d_x(N_{xW}+N_{Wx})\right]
    +\sqrt U N_W+\sqrt{UM}(V+V^\dagger)+M Z+K .                   \tag{1}
$$
First take $U\to\infty$, then $M\to\infty$, at fixed length.
$K$ is an arbitrary fixed bond sum of the same translation and
range class. The surviving spectrum, with multiplicity, converges
to that of the compression of $K$ to the stated word space.

Use the positive root $v$ of $42v^2+95v-14=0$, and
$w=-21v/40$. The last two columns in the following table are
used only where defined.
$$
\begin{array}{c|cc|cc}
 x & L_x & R_x & l_x & r_x\\\hline
 0 &(-1,-1)&(0,0)&0&1/2\\
 1 &(2,2)&(0,0)&3/10&1/5\\
 B &(2,27/80)&(0,0)&-1/20& -\\
 A &(0,0)&(v,w)& -&11/20+v+w
\end{array}
$$
Write $c_s>0$ for the two amplitudes specified just below,
$|c\rangle=\sum_{s\in C}c_s|s\rangle$, $P=|c\rangle\langle c|$
and $O=c_B c_A(|B\rangle\langle A|+|A\rangle\langle B|)$.
With single-letter projectors denoted by brackets, take
$$
\begin{aligned}
 V={}& |WW\rangle\langle BA|
 +\sum_{x\in D\cup C,\,s\in C}c_s
 \big(L_{xs}|xW\rangle\langle xs|+R_{xs}|Wx\rangle\langle sx|\big),\\
 Z={}&\sum_{i\in D}(l_i[i]\otimes P+r_i P\otimes[i])
 +l_B[B]\otimes O+r_A O\otimes[A]\\
 &+p_{BB}[BB]+p_{BA}[BA]+p_{AA}[AA].
\end{aligned}
$$

To specify the numbers extend $l,r$ by zero outside **data**
only for the next formula. Define
$$
 q(x,s,y)={\bf1}_{x\in D}l_x+{\bf1}_{y\in D}r_y-
                   \frac{(L_{xs}+R_{ys})^2}{d_x+d_y}.
$$
Use a word as shorthand for the three arguments. Set
$$
\begin{aligned}
 c_B^2&=\frac{3/16}{q(0BA)-q(1BA)},&
 c_A^2&=\frac{3/16}{q(BA0)-q(BA1)},\qquad h(x,s,y)=c_s^2 q(x,s,y),\\
 p_{BA}&=1/8-h(1BA)-h(BA1),\\
 p_{BB}&=7/16+h(1BA)-h(0BB)-h(BBA),\\
 p_{AA}&=7/16+h(BA1)-h(AA1)-h(BAA).
\end{aligned}
$$
Both squares are positive, about $0.844,0.752$. The
[exact table check](table.py) evaluates these expressions in
$\mathbb Q(\sqrt{11377})$.

## Eliminating the auxiliary state

The $U$ kernel is the union in the word basis of the all-W
ring and the words avoiding both $W$ and $AB$. Its complement
has diagonal gap at least $1/2$ in these units. $V+V^\dagger$
has zero compression since one or two changed sites cannot
connect the two parts. At bounded spectral parameter eliminate
the complement. Its inverse is the inverse of the high
diagonal divided by $U$ plus $O_{L,M}(U^{-3/2})$. The bounded
corrections can mix the all-W ring with the other part only
by $O_{L,M}(1)$, while the all-W ring costs $L\sqrt U$.
Its subsequent elimination has vanishing effect. This deals
with the absence of a $WW$ cost in the highest diagonal.

On a surviving word the two-W image has a unique reverse.
For $x BA y$ it contributes $-1/(d_x+d_y)$ in units of $M$.
A single-W image replaces the central carrier of $x s y$.
The two source amplitudes add before the inverse. It returns
only at that site, giving the negative rank-one matrix
$$
   - c_s c_t (L_{xs}+R_{ys})(L_{xt}+R_{yt})/(d_x+d_y)
$$
in the species indices. There is no mixing between the one-
and two-W images in the diagonal inverse. For both species
to be legal requires $x\in\{0,1,B\},y\in\{0,1,A\}$. At all
nine such contacts one has
$$
        (L_{xB}+R_{yB})(L_{xA}+R_{yA})=(d_x+d_y)(l_x+r_y).
$$
For two exterior bits this uses the four fractions
$1/2,1/5,4/5,1/2$. A left B and a bit use
$2(27/80)=27/40$. For a right A and a bit substitute
$vw=(5/2)(v+w)-7/40$, and with B and A use also
$2w+(27/80)v=-(3/2)(v+w)$. Both identities follow
from the chosen quadratic and linear equations. Thus $Z$
cancels every off-diagonal entry. The diagonal in units
of $M$ is exactly
$$
    \sum_{xsy,\ s\in C} h(x,s,y)+
    \sum_{p\in\{BB,BA,AA\}}p_p N_p
      -\sum_{x BA y}\frac1{d_x+d_y},                              \tag{2}
$$
where sums over displayed words count all occurrences.

## Exhausting the runs

A nonconstant run of carriers must be $B^j A^k$ because
$AB$ is absent. Each letter past the second of its type
adds $p_{ss}+h(sss)$, respectively in $(0.88,0.89)$
and $(0.46,0.47)$ for B and A. This also gives the
per-site cost on each constant carrier ring. For lengths
up to two of each type the complete check of (2) is below.
The two exterior bits are in order $00,01,10,11$.
Entries marked positive by a lower bound use that bound
in every column.

| Run | Costs |
|---|---|
| B or A | zero for every pair |
| BB | above $1.86$ |
| AA | above $0.04$ |
| BA | $0,9/80,9/80,0$ |
| BBA or BAA | above $0.08$ |
| BBAA | above $0.22$, zero, above $0.29$, above $0.06$ |

For example BA has pre-return price $1/8$ plus $3/16$
per exterior zero. Subtracting the WW inverse gives
the equality test. The bounds in the table and on the
two slopes follow by substitution with
$0.13884548<v<0.13884549$, or by the exact checks.
The costs add even when two runs use the same bit.
Thus every nonzero cost on the surviving space exceeds
$1/50$. Eliminating it at large $M$ proves the claim by
the finite-dimensional Schur complement. The high spaces
in both steps diverge positively and the bounded eigenvectors
have vanishing components there.

## Costs and checks

Before including $K$, the directed source list has nine
entries plus their reverses. The compensation $Z$ uses
five further reversible pairs and nine diagonal projectors.
The high diagonal uses nine bond projectors and one site
price. These are literal supports in the displayed projector
convention, before collecting overlaps or redistributing
onsite entries. The constants tie the amplitudes, leaving
two variable scales $U,M$ once the strength of $K$ fixes
the energy unit. The coefficient hierarchy is large.
For example the difference between the entries flipping
$B$ to $W$ after 1 and 0 is $3c_B\sqrt{UM}$, while
the difference between the entries flipping $B$ to $A$
after 1 and 0 is $(3/10)c_B c_A M$ with the other neighbor
fixed. The ratio $10\sqrt{U/M}/c_A$ is unaffected by
constants, bond gradients or a common energy unit.

Codex GPT-6, 2026-12-19. No independent review.
Use [SymPy](requirements.txt) and run `python3 table.py`
and `python3 columns.py` here, about four seconds total.
The [first test](table.py) verifies all nine cancellations
and the exact positive bounds of $1/50$ for the run test
([output](table.txt)). The [second test](columns.py)
builds literal bond rows, forms the two-step columns
without decomposing the word into runs, and compares the
zeros against the stated grammar through nine sites up
to rotation ([floating-point residuals](columns.txt)).
