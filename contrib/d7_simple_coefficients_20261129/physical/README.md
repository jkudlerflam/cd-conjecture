# Literal costs, physical rephasings and a sparse two-flavour seed

November 29, 2026. OpenAI Codex researcher `/root/simple_physical`,
GPT-6.2 Astra with Max reasoning. The independent AI auditor
`/root/simple_auditor` rebuilt the two-flavour hopping from signed physical
words. The three-flavour sources and their separate checks are in the
[search](../search/) and [audit](../audit/) directories.

## Finite two-flavour result

**[Proved finite leading algebra, independently checked.]** Take `K=0`,
`nu=Delta=1/2`, the same six unit walks, the right conversion of strength
`g`, and the antisymmetric port of strength `lambda`. With
`U=lambda² g²/216`, retain exactly one weak field `U P_R1` and one weak
swap `U(1+i/8) |L1 L0><L0 L1| + h.c.`. The other field and swap vanish.
All nonzero microscopic coefficients are specified by small rationals
and `g,lambda`. The orthonormal leading symbol has four simple roots and
all ten unordered pair products separated by chord **greater than
0.241795829512**. The earlier two-flavour seed used both fields and both
swaps. Its weak spreads were about 133.54 in real quadratures and 2.04
in complex magnitudes. Here they are exactly **8** and **sqrt(65)/8**.
[Earlier seed](../../unbounded_smaller_d_20261128/compression_rules/README.md)

| Cell momentum | Physical eigenvalue slope in units `tau=lambda²g²/16` |
|---:|---:|
| 0.3162417360 | −0.001325986916 |
| 0.9103752482 | +0.000612930237 |
| 2.4070897791 | −0.000131625630 |
| 2.6494785439 | +0.000148810570 |

For the three-site cell, the vacuum path probabilities are `(1/4,1/2,1/4)`.
Writing fields and swaps in units `tau`, the projected diagonal is
`((3uL+uR)/4,(uL+3uR)/4)` and the upper off-diagonal is
`(kappaL+kappaR)/4`. Thus one physical rail can supply any desired
complex hopping of this particular two-orbital cell. The changed active
increment gives the scalar mass `sqrt(2)+1/2`. The charged paths still
share the same real resolvent and the antisymmetric port. The combined
on-cell self-energy cancels by the established transpose symmetry.
[Signed-word audit](../audit/)

For an independent exact certificate use the previous scalar inverse with
rational endpoints for the new mass. The pair-path resolvent
`R(m)=(2m I−A⊗I−I⊗A)^(−1)` is entrywise nonnegative for `m>sqrt(2)`
by its Neumann series. Since `R′=−2R²`, each entry decreases with mass.
Every `−T_ij` is a sum with positive coefficients of products of three
such entries. Two exact rational inverses therefore enclose the entire
hopping matrix over a mass interval. At every rational
`q=tan(k/2)` endpoint, both sine and cosine are rational. Direct
interval evaluation of the physical two-by-two determinant gives four
disjoint strict sign changes. The numerator degree is at most four,
which forces all four roots to be simple and excludes a root at `pi`.
At a crossing its physical slope equals `(d det h/dk)/tr h`.
[Exact certificate and intervals](certify_n2.json)

**[Proved open region.]** Allow each of `uL,uR,Re/Im kappaL,Re/Im
kappaR` to vary independently by `10^-6` in `tau` units, including
coordinates that vanish at the center. Also vary `Delta` by `10^-6`
in walk-energy units. All four strict sign changes persist and all ten
pair products remain separated by chord **greater than 0.132499110879**.
The calculation encloses each root with a rational interval and uses
`|dz/dq|=2/(1+q²)` for its image `z=e^(ik)`. Both the box and the slopes
apply to the leading band on an orthonormal cell. The interacting
infrared spectrum requires an additional finite-coupling argument.
[Reproducible calculation](certify_n2.py)

## Exact phase freedom of all seven physical states

**[Proved.]** A common diagonal on-site unitary leaves each LL or RR swap
amplitude exactly invariant. Its input and output have identical on-site
letter counts. Even a position-dependent diagonal unitary cannot make
all old walks, conversion and a genuinely complex swap simultaneously
real. Write `d_S(j)=theta_(S1,j)−theta_(S0,j)` and
`e(j)=theta_(B,j)−theta_(A,j)`. Real W walks for both bits give
`d_L(j)=d_R(j+1)` modulo `pi`. Comparing walks with heads A and B gives
`e(j+1)=e(j)` modulo `pi`. The real conversion gives
`d_R(j+1)=e(j)` modulo `pi`. Both bit differences are consequently
constant modulo `pi`, so neither swap phase changes modulo `pi`.

Allow the transformed bulk coefficients to be complex and one-site TI.
Subtracting the same phase equations shows that `e(j+1)−e(j)=omega`
is a constant modulo `2pi`. Both `d_R(j+1)−d_R(j)` and
`d_L(j+1)−d_L(j)` equal `omega`. Each swap phase changes by `−omega`,
the B/A walk-amplitude ratio for either bit changes by `+omega`, and
the relative BA/AB port amplitude changes by `−omega`. The two swap
phases have only a *common* freedom. In particular the relative
phase `arg(kappaL/kappaR)` and `arg(kappaS w_B,a / w_A,a)` are exact
invariants when the indicated amplitudes are present.

One explicit transformation has `theta=±pi/8` and
`D_j|s>=exp[i(j theta q_s+delta_s)]|s>`, where
`q(L_a)=q(R_a)=2a`, `q(W)=0`, `q(A)=−1`, `q(B)=1`.
Take `delta_L1=2theta`, `delta_A=−theta/2`, `delta_B=3theta/2`
and the remaining offsets zero. The complete transformed bond has

```
walk(H,a)' = walk(H,a) exp(i q_H theta)
port(BA)'  = lambda              port(AB)' = −lambda exp(2i theta)
g'         = g                   kappa_S' = kappa_S exp(−2i theta).
```

The on-site fields are unchanged. These identities hold on every open
chain and exactly on periodic rings with `L` a multiple of 16. Other
periodic lengths generally have a closing charge twist. Integer phase
exponents in `bond_costs.py` check every directed rule across all 16
bonds, including the closing bond. Translation by a cell of length `b`
changes `D` by a global charge rotation. A charge-two one-particle
excitation acquires the same momentum shift of magnitude `2b|theta|`
in every orbital, preserving cell-momentum slopes and differences of
pair sums. A diagonal rephasing is the transformation class considered
here.

For the zero-field three-flavour point `kL=(1/1000+3i)U`, `kR=−5iU`,
choose `theta=pi/8`. Its weak quadrature spread becomes `5/2.999`,
about **1.66722**. The microscopic support stays at 25 minimal-range
matrix units, while the number of real Hermitian terms rises
from 15 to 21. The weak modulus spread remains approximately 5/3.
The near-antiparallel phase offset `atan(1/3000)` is invariant, and in
the new representation `Re kL′−Im kL′=sqrt(2) U/1000`. Removing a tiny
printed quadrature thus trades it for a difference of comparable
quadratures and additional complex backbone transitions. For the
collinear tuple `kL=−60(1−i)U`, `kR=98(1−i)U`, choose `theta=−pi/8`
to make both swaps real. There are then four complex A/B walks and
one complex port. Its real-term count increases from 18 to 21.

## Counting and normalization

Each real Hermitian exchange quadrature uses `E+E†` or `i(E−E†)`
without a factor of two. A complex-amplitude count uses each directed
matrix unit, including its conjugate. The backbone has six walk supports,
two port supports and one conversion support. A common on-site rotation
of the active `A,B` doublet preserves its antisymmetric two-head output
`BA−AB` up to the determinant phase. Its Schmidt rank is two, so it
cannot be compressed into a single product output by such rotations.
In the shortest-range
representation use one on-site projector per nonzero site energy relative
to the common `L0,R0` reference. Subtracting the trace is equivalent to
using `P_s−I/7` in this representation. The symmetric distribution of an
on-site term between the two sites removes the telescoping freedom.
The walk magnitude fixes the overall positive scale. All selected
examples use `K=0`, deleting the four explicit illegal-pair projectors.

Here `U` has the separately displayed value for each row. The smallest
and largest **full** coefficients below refer to the minimal-range
representation for sufficiently small nonzero `g,lambda`. `Delta` is an
independent active/W splitting. The literal A and B on-site energies
are `nu+Delta`.

| Member and microscopic background | `U/(lambda²g²)` | Directed transitions + on-site units | Real terms including on-site | Weak real / modulus spread | Smallest full real / modulus coefficient | Largest full coefficient |
|---|---:|---:|---:|---:|---|---:|
| `n=2`, R1 field `U`, LL swap `(1+i/8)U` | 1/216 | 20 + 4 | 15 | 8 / 1.00778 | `U/8` / `U` | 1 |
| `n=3`, no fields, `kL=(1/1000+3i)U`, `kR=−5iU` | 1/230 | 22 + 3 | 15 | 5000 / 1.66667 | `U/1000` / `sqrt(9+10^-6) U` | 17/16 |
| `n=3`, L1 field `U/1536`, `kL=3iU`, `kR=−5iU` | 1/230 | 22 + 4 | 15 | 7680 / 7680 | `U/1536` in both | 17/16 |
| `n=3`, fields `(−47,84)U`, swaps `(−60,98)(1−i)U` | 1/24929 | 22 + 5 | 18 | 98/47 / (98 sqrt(2))/47 | `47U` in both | 31/27 |
| `n=3`, small integer coefficients `(-12,19,-14,21,21,-34)U` | 1/16594 | 22 + 5 | 18 | 2.83333 / 3.33021 | `12U` in both | 37/31 |
| `n=3`, balanced coefficients `(-51/59,16/13,-29/32,15/17,29/23,-57/40)U` | 1/1200 | 22 + 5 | 18 | 1.64853 / 2.20121 | `51U/59` in both | 5/4 |

The six-component rows use the order `uL,uR,Re kL,Im kL,Re kR,Im kR`.
Their quadratic certificates, slopes and joint mass/weak intervals are
in the [independent audit](../audit/README.md).

With `K=0` and unit walk the unrestricted six-weak-coordinate model has
ten independent real parameters, four of them `nu,Delta,g,lambda`.
Each sparse row in the first three lines has three free weak quadratures
if its listed components may vary independently, hence seven free
parameters with those four backbone controls. The collinear row at
fixed phase has four freely variable real weak amplitudes, or eight
together with the four backbone controls. Within that row the fixed
integers `−47,84,−60,98` tie the four weak amplitudes to one scale.
For every displayed seed `nu,Delta` are fixed and the single weak scale
is determined by `g,lambda`. There are therefore two freely variable
continuous parameters along that supplied family, or one upon further
choosing `g=4 lambda`. These constraints do not delete matrix units.

The chemical potential `nu P_H` selects among head numbers. On a ring
`sum B_i = N_H + F`, where `F` is the number of LR pairs, since
`B_i=1−P_L(i)−P_R(i+1)+P_L(i)P_R(i+1)`. Trading the head number for
`sum(B_i−Pi_LR)` moves operator support. Subtracting `nu I` shifts all
four data energies and changes only the common energy reference.
The charge and head number may be fixed inside a calculation, whereas
global energy selection compares sectors with different values.

For a literal `49×49` view the script also reports every nonzero matrix
unit of the symmetric bond `(o⊗I+I⊗o)/2+h_off`, both with the L0
reference and with its trace removed. For example the collinear row has
67 directed units in the reference gauge, 71 in the traceless gauge,
and 27 when one-site projectors are written once. The smallest raw
symmetric diagonal in its reference gauge is `(84−47)U/2`. Centering
can instead put small data fields into the *differences* of order-one
diagonals. The three counts specify the representation explicitly and
give identical periodic-chain energy differences. [Full costs](bond_costs.json)

## One finite-coupling selector witness

**[Proved within the stated finite-ring comparison.]** Keep the original
unbiased clock and choose `nu=1/2` at `n=2`, `nu=1` at `n=3`.
For any interior chemical potential in the target-length plateau,
let `b=n+1`, `E(l)=nu−2 cos(pi/(l+1))`, `e*=E(b)/b`, and
`F(l)=E(l)−l e*`. Set

```
sigma = min(−e*, F(b−1), F(b+1))
gamma = min(−e*, F(b−1)/(b−1), F(b+1)/(b+1)).
```

Discrete convexity of `E(l)` bounds `F(l)>=sigma` at every other live
length. The adjacent-density difference, whose sign changes once,
gives `F(l)>=l gamma` there. Headless excess `−l e*` obeys both bounds.
The published cut-and-replace proof consequently applies with these
constants for any such `nu`. The active-copy comparison needs
`Delta>|g|`. Writing the background fields and swaps in physical units,
take `eps=max(|uL|,|uR|)+max(|kL|,|kR|)`. The strict sufficient
conditions are `eps<gamma` and
`sigma(1−eps/gamma)−2 sqrt(2)|lambda|>0`. Every wrong cell on any
compatible ring costs at least the last margin against the fully
selected global ground sector. The parity trial state keeps the
interacting open runs in both comparisons. This statement minimizes
over charge and requires the head-independent original walks and
backgrounds. [Full cut-and-replace proof](../../d7_campaign_20261129/NONZERO_PORT.md)

At `g=1/32`, `lambda=1/128` one has `lambda²g²=2^-24`.
The common fixed amplitudes witness strict nonzero-port cell-pattern
selection for all displayed tuples. Rounded lower bounds and actual full
spreads are as follows.

| Original gauge | `sigma` | `gamma` | Defect lower bound per wrong cell | Full real / modulus coefficient spread |
|---|---:|---:|---:|---:|
| One rail, `n=2`, `Delta=1/2` | >.10091742774 | >.02522935693 | >.07882033861 | 2.8991e10 / 3.6239e9 |
| No field, `n=3`, `Delta=1/16` | >.04049167836 | >.00809833567 | >.01839458497 | 4.0999e12 / 1.3666e9 |
| L1 field, `n=3`, `Delta=1/16` | >.04049167836 | >.00809833567 | >.01839458497 | 6.2975e12 / 6.2975e12 |
| Collinear, `n=3`, `Delta=4/27` | >.04049167836 | >.00809833567 | >.01839458879 | 1.0217e10 / 1.0217e10 |
| Small integers, `n=3`, `Delta=6/31` | >.04049167836 | >.00809833567 | >.01839459039 | 2.7690e10 / 2.7690e10 |
| Balanced, `n=3`, `Delta=1/4` | >.04049167836 | >.00809833567 | >.01839459067 | 2.9113e10 / 2.9113e10 |

For the zero-field row, the `pi/8` charge twist brings the *full* real
spread to **1.9334e9** at this witness. The selected-sector theorem
addresses the cell tiling. At the same `g=1/32`, the IAS calculation
retaining conversion to all orders at port order `lambda²` found **zero
quadratic Fermi points** for all four tested three-flavour tuples
(collinear, small integers, no field, and balanced). The two-flavour
tuple retained four. Thus the selector witness and its full coefficient
ratios cannot also serve as evidence for six crossings there. On the
tested grid, six crossings first return at `g=1/128` for the small
integers and balanced tuples, at `1/512` for the collinear tuple, and
at `1/2048` for the zero-field tuple. With `lambda=1/128` held fixed,
the full spreads in their rows then increase by factors 16, 256 and
4096, respectively, by the explicit `1/(lambda²g²)` scaling. These
crossings are in the quadratic part of an interacting effective
operator. Many-cell matching and the microscopic infrared limit remain
open. [Independent finite-conversion audit](../audit/README.md)
and [literal witness data](bond_costs.json).

Run the two local standard-library calculations from the repository root.
They finish in under one second and use only the scalar nine-by-nine
pair resolvent and elementary one-bond enumerations.

```sh
python3 contrib/d7_simple_coefficients_20261129/physical/certify_n2.py
python3 contrib/d7_simple_coefficients_20261129/physical/bond_costs.py
```
