# Record-controlled endpoint rotations with no extra letter

**[Proved, stationary dimers, fixed-ring limits.]** On five
physical letters, a one-site translation-invariant Hermitian
nearest-neighbor bond gives the full flip-on-hop table
with **both far turns**, plus the same asymmetric scalar
endpoint profile on both legs. The legs have exactly the
operators used by the [recorded edge read](../edge_readout_20261219/README.md),
with the turn strengths specified below. A short marker
with record 0 turns an arriving particle. Record 1 gives
no turn. No additional head or vacancy state is assumed.

This improves the [two-channel case](CONTACT.md) on the
same limiting space of matched dimers, data and isolated
carriers. The assertion about individual legs is on invariant
subspaces of this coefficient. The remaining tasks include
selecting neutral layouts, launching a correlated pair of
heads and resetting the record. There is no assertion of a
microscopic CFT.

## Tuning the two extension costs

Use [case 2](CONTACT.md#the-two-choices-of-prices), with
the same order of limits and $a=1,b_0=1/8,x_*=2\mathrm i$.
Introduce positive $\mu,\nu$ independent of the limits.
Change just $d^l_A=e$ and $d^r_B=f$ in the high diagonal,
using the actual resulting $h$ in the bond prices. To give
the formulas, first evaluate that case at
$r=1,\eta=0,e=f=1/2$. Call its $p_{AA},p_{BB},c_B^2,w$
respectively $P_A,P_B,q,w_*$. Use
$$
 e=\frac{|w_*|^2}{P_A+(1-\mu)\eta}-b_0,\qquad
 f=\frac{2q}{P_B-4q/3+(1-\nu)\eta}-1.                       \tag{6}
$$
These are independent of $r$. For small enough $\eta$
one has $-.04<e<-.03$ and $.41<f<.44$ by substitution
of the case 2 root disk. One diagonal coefficient is now
negative. Every non-wrapping W interval still costs the
sum of its two exterior charges, at least $e+b_0>.08$.
This argument includes intervals crossing the periodic
join. The all-W configuration still has its intermediate
site price. The first elimination is therefore valid.
The nine cancellation identities use neither changed
coefficient.

At $r=1$ the extension cost of one extra A beyond the
second is $P_A+\eta-|w_*|^2/(e+b_0)=\mu\eta$. The extra
B costs $P_B+\eta+q(2/(1+f)-4/3)-4q/(1+f)=\nu\eta$.
The two changes cancel against the price definitions on
the outer sites of AA and BB, leaving the previous pure
pair costs at $r=1$. The mixed run prices BAA and BBA
are still $\eta$, BBAA costs $2\eta$. Hence all unwanted
runs still have strictly positive cost at small fixed
$\eta$ for $r$ sufficiently close to one, by continuity
and the slope test. In particular the carrier-only
rings are covered. The four-letter words BAAA and BBBA
will now cost $(1+\mu)\eta$ and $(1+\nu)\eta$ as
$r\downarrow1$.

## Making a trimer amplitude depend on its neighbor

Keep the [bulk prescription](CONTACT.md#adding-the-trimer-paths),
with the same factorization of $D_{Ai,jB}$ and the
updated table. Modify (5) so that at the $\sqrt{M\eta}$
scale after the $U$ elimination the following additional
rules apply in the $r\downarrow1$ limit. The symbols
$\gamma_i^s$ are arbitrary complex numbers.

| Target | Exterior condition | Input $A i$ | Input $i B$ |
|---|---|---:|---:|
| AA | bit to right | $\alpha_i^A$ | $\beta_i^A$ |
| AA | A to right | $\gamma_i^A$ | 0 |
| BB | bit to left | $\alpha_i^B$ | $\beta_i^B$ |
| BB | B to left | 0 | $\gamma_i^B$ |

The other exterior carrier in either case would give a
forbidden AB. These rules require only bonds. Here is the
literal construction for each input $p$ and target $ss$.
Use the notation $v_s$ of the [walk](WALK.md#a-local-prescription-for-bulk-entries).
Write $d,d'$ for the two desired amplitudes in the
appropriate column, ordinary and exceptional. Put
$$
  F_A(y)=c_A\overline{v_A(A,y)},\qquad
  F_B(x)=c_B\overline{v_B(x,B)},\qquad
  t=\frac{d-d'}{F_s(s)-F_s(1)},\qquad b=d+t F_s(1).
$$
At $r=1$ the two data values coincide. The A difference
without the weight is $\overline{w_*}/(e+b_0)$, and the
B difference is the conjugate of
$(2\mathrm i-(1+\mathrm i))/(1+f)$. Both are nonzero.
Use $b$ in place of the amplitude in (5), and on each
bond add the following row and its adjoint:
$$
 \sqrt{U\eta}\, t\, |A W\rangle\langle p|\quad(s=A),
 \qquad
 \sqrt{U\eta}\, t\, |W B\rangle\langle p|\quad(s=B).
$$
These add at most eight reversible pairs, with four new
complex choices of $\gamma$ before specifying a schedule.
The additional scales and tunings remain substantial.

Indeed the cross term with the original $\sqrt{UM}$
source gives exactly $-tF_s$ in units of $\sqrt{M\eta}$.
The other species on return would make AB, so is projected
out. The square of the new source is $O_L(\eta)$ after
the first elimination and its cross with the walk source
is $O_L(\sqrt{\eta/M})$. The square remains a bounded
direct perturbation when eliminating $M$ and disappears
at the final limit. The support of the trimer moves still
obeys the previous no-guard-denominator test, so one can
take the displayed table at $r=1$ inside the last return.

## The extra returns

From the dimer-only space, neither equal pair is present
initially. Creating AA can have a surviving inverse only
if the new A run starts at the A of a BA. A bit on its
left would give an expensive pure run, and a preceding
singleton A likewise gives a pure run. If the left
neighbor is B it was the only B there. The next letter
on the right is a bit or an isolated A. If instead the
left neighbor is already the A in a BA, the input pair
must start with a bit. Its ending B can be followed by
a bit or A, but that last case has zero amplitude.
Thus the only retained runs are BAA and BAAA. The
reflected argument gives BBA and BBBA. In particular
the longer mixed runs with small extension cost do not
occur in the return.

For BAA the old square is unchanged. For BAAA label the
sites of that run 1 through 4, with bit $i$ immediately
before it. On 2,3 only $A i$ can supply AA since
the following A suppresses $i B$. This input has
the head A at site 4. On 3,4 only $i B$ is possible,
since an input starting with A would have a run BAA.
This input has the head B at site 4. Both bit labels
are forced by the matching rule. Thus this is a
two-component return at $i BA i C$ with no movement
of the dimer. Reflect to get the other two-component
return at $C i BA i$. These statements use the
exterior bits of the virtual run, which are unchanged,
so they apply also near other markers. In species order
A,B the two new matrices are
$$
 \begin{array}{c|c|c}
    \text{contact}&p&\text{matrix}\\\hline
    i BA i C&(\gamma_i^A,\beta_i^A)&-p^\dagger p/(1+\mu)\\
    C i BA i&(\alpha_i^B,\gamma_i^B)&-p^\dagger p/(1+\nu)
 \end{array} .                                                   \tag{7}
$$
Here $p$ is a row. The squares give a change of species
with no change to the other sites. This exhausts the
modifications to the [trimer result](CONTACT.md), including
its original diagonal contact terms.

## One exact schedule

Take $\mu=1,\nu=7$, ordinary hopping one and flip strength
$g>0$. For the two rank-one contributions use real vectors
$$
 \alpha^A=(d,1),\quad \beta^A=(g,0),\quad
 \alpha^B=(\sqrt2 g,0),\quad \beta^B=(-d/\sqrt2,1/\sqrt2),
 \qquad d=\sqrt{1+g^2/2}.
$$
They sum as outer products to $gX$. Complete the
[edge table](../edge_readout_20261219/README.md#specification)
in the other three blocks. Set
$\gamma^A=(-g,0)$ and $\gamma^B=(\mathrm i\sqrt2g,0)$.
Add $4(N_C-2N_{BA})$ for the carrier mass. This mass
term vanishes on layouts with just data and dimers.

Take dimers with distinct guard sites and at least one
interior bit per gap. As the reference energy subtract
$-|\alpha_i^A|^2-|\beta_i^B|^2$ per marker of record $i$.
With at most one singleton per gap no term between two
singletons is sampled. At cut zero to the right of a
marker, the lost negative trimer price contributes
$|\alpha_i^A|^2 I$, and at the last cut to the left of
one it contributes $|\beta_i^B|^2 I$. After adding (7)
the exact extra terms are
$$
 \begin{array}{c|cc}
 \text{adjacent record}& 0\text{th cut}&\text{last cut}\\\hline
 0&I+(g^2/2)X_C& I/2+(g^2/4)Y_C\\
 1&I&I/2
 \end{array}.
$$
In particular from record 1 on both legs toward record
0, only the far turns are present. The real $X_C$ and
imaginary $Y_C$ have the required orientations. The
common diagonal profile has endpoint costs $1,1/2$
in spatial order. The layout, records and occupation
assumptions are invariant under this limiting
Hamiltonian. They have not been selected as its ground
pattern.

Run `python3 turns.py` here with the standard library, about
three seconds. The [test](turns.py) checks the limiting
prices and enumerates all words in the dimer code on
rings of lengths five through nine. It groups the literal
amplitudes by intermediate word, testing the complete
input lists and all shifts for both four-letter runs.
[Counts](turns.txt). Codex GPT-6, 2026-12-19.
No independent review.
