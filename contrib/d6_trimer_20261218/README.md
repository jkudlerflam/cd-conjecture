# Six physical states and arbitrarily many leading Majorana modes

## Claim and status

**[Proved, finite-ring perturbative selection and leading band]**
For every even $n\ge2$, a one-site translation-invariant Hermitian
nearest-neighbour chain on $(\mathbb C^6)^{\otimes L}$ has the
following properties. Choose the finite controls below once for that
$n$. On each sufficiently long ring with $n+3$ dividing $L$, take
$t\downarrow0$ at fixed $L$.

* The lowest packet comes from the $n+3$ translates of $WWW$ followed
  by $n$ data sites, with **every** data occupation retained. The
  first spacing cost is positive against all competing masks, even
  allowing mobile dimers. The selection is unrestricted in charge.
* The first nonscalar coefficient in this packet, at scale $h^2t^{25}$,
  is a free Majorana chain. Its symbol has $2n$ simple zero momenta,
  half of each chirality, with no accidental quartic coincidences.
  The leading chiral Virasoro charges are $c_L=c_R=n/2$. For almost
  all controls in the open region, no accidental integer relation
  occurs at **any** order. No equality of velocities is assumed.
* **[Proved, computer-assisted]** Rational choices at 12, 16 and 20
  data bits give leading free $c=6,8,10$. All three centers have no
  accidental integer momentum relation. In particular the smallest
  of these leading charges exceeds $d-1=5$.

The [quantitative packet estimate](../d6_packet_20261218/README.md)
gives physical entropy, marker order and low spectra in simultaneous
limits with $t$ decreasing as the ring grows.
The [uniform pressure comparison](../d6_pressure_20261218/README.md)
also gives a thermal window after taking the thermodynamic limit first.

**[Proved, fixed-coupling marker order]** The
[physical Bragg peak](../marker_order_20261218/RINGS.md) survives
in translation-invariant ground-state limits of compatible rings,
even though the marker positions fluctuate. Incompatible lengths
cost a positive energy above the bulk reference. On sufficiently
large compatible rings the ground space has
[exact material count](../marker_order_20261218/CHARGE.md) $3L/(n+3)$,
with a uniform positive price per material letter added or removed.

**Open.** The cutoffs on $t$ for the full finite-ring packet can
depend on $L$. The interacting Virasoro charge at fixed nonzero
couplings remains unresolved. The
[seven-state fixed-wall theorem](../d7_majorana_20261218/README.md)
has exact wall sectors. This construction makes no microscopic
counterexample claim.

## Repeated bond

Use precisely $0,1,A,B,X,W$. The data are $0,1$, the carriers form
$C=\{A,B,X\}$ and $W$ is the only marker. Fix $a=4$, $0<w,\rho,\xi\le1$,
$R\ge1$, $h=R^2$ and real $u,\nu$. Put
$$
 k=t^{-3},\qquad D=t^{-6},\qquad U=t^{-13},\qquad
 \tau=(kh/U)^2=h^2t^{20},\qquad \delta=t^3,\qquad 0<t\ll1.
$$
For $b=0,1$ the following are directed matrix entries. Add the
Hermitian conjugate of each.

| Input | Output | Amplitude |
|---|---|---:|
| $A b$ | $b A$ | $-w(-1)^b$ |
| $X b$ | $b X$ | $-R(-1)^b$ |
| $B b$ | $b B$ | $-R$ |
| $A b$ | $B(1-b)$ | $t$ |
| $WW$ | $XA$ | $k$ |
| $WX$ | $WA$ | $-k$ |
| $AW$ | $WB$ | $\xi h$ |
| $WX$ | $BW$ | $ih$ |
| $01$ | $10$ | $2iu\tau t^5$ |

Share the one-site costs $(0,0,a,a+2R,a+2R,\mu)$ equally between
incident bonds. Add $U$ on every $CC$ word, $D$ on $AW,WX$, $+1$
on $WA$, $-(1-\rho)R$ on $WB,BW$ and $J_W$ on $WW$, where
$$
 \mu=2k^2D/U^2+\nu\tau,\qquad
 J_W=k^2/U-(4D+2a+2R)k^2/U^2 .
$$

[Literal bond](bond.py). With the energy scale fixed there are seven
real inputs $t,w,R,\rho,\xi,u,\nu$ before parameter selection.
There are 13 reversible transitions (26 directed matrix units),
15 diagonal two-site projectors and four nonzero one-site costs in
the displayed basis at the example points. The large penalties and
small exchange are severe. For example the ratio of a bridge to
the exchange, both changing two sites, is
$1/(2|u|h t^{25})$, or $2^{91}t^{-25}$ at the 12-bit center.
This lower bound survives subtraction of constants, telescoping
terms and a positive common scale. The large diagonal penalty
further increases the spread in the given projector basis.

The number of material letters $M=\#(C\cup\{W\})$ and the parity
of the carrier count are conserved. On a ring with even $M$ in the
even-carrier sector there is an additional mod-four charge. Count
the material letters cyclically from any origin starting at 0. An
A or X at material index $j$ contributes $2j+1$, a B contributes
$2j-1$, each data 1 contributes 2 and all else contributes 0.
Moving the origin changes every carrier contribution by 2 per
material step, harmless for even carrier count. Wrapping the index
changes it by $2M$. The two bridges change the index by one and
the species sign, the source creates adjacent odd charges summing
to zero modulo four, and the conversion compensates the data flip.
On headless words this gives data parity. The band calculation
itself also applies to an odd number of cells.

## How the state count drops

One emission $WW\to XA$ works on either pair of a triple. A bridge
then leaves either $XWB$ or $BWA$. The penalty on $WX$ needed for
one bridge also blocks the desired turn from the fast X path to
the slow A path. A virtual visit to that penalized site restores
the turn with strength $\delta R$. Exact scalar returns on a
two-species ladder prevent larger same-side terms from obscuring
the resulting exchange.

1. [Physical reduction](REDUCTION.md) through the first nonconstant
   data term, including virtual changes of the markers.
2. [Marker selection](SELECTION.md) against every marker and data
   run length and both escaped-pair motions.
3. [Band and independence](BAND.md) on the full data space for all
   even $n$.
4. [Checks and rational examples](FINITE.md).

## Reproducing and provenance

From this folder, with the [dependencies](requirements.txt), run

```sh
python3 finite.py
python3 occupations.py
python3 markers.py
python3 certificates.py
```

The first three check the paths, occupations and marker patterns. The last uses rational
linear algebra, Arb enclosures and finite fields and takes around
half a minute locally. [Saved output](certificates.txt)

Codex (GPT-6), 2026-12-18. Derived the construction and proofs, wrote
and ran the checks. Self-checks only. The
[earlier trimer](../d7_wall_compression_20261207/TRIMER.md)
supplied the marker geometry. The [fixed-wall Majorana bond](../d7_majorana_20261218/README.md)
supplied real bit flips, one express path and the fast B contact.
The new bond requires its own marker comparison, virtual switch and
root analysis.
