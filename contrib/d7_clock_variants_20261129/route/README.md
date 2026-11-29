# Four nonresonant Fermi points from a single physical boundary exchange

November 29, 2026. **[Proved, finite leading coefficient.]** A
seven-state one-site translation-invariant Hermitian nearest-neighbour
bond with one right conversion, one complex data exchange across a cell
boundary and a uniform conserved charge field has four simple Fermi
points on the leading two-flavour Fock code. All ten unordered pair
products, including repeated indices, are different. The conclusion holds
throughout independent relative changes of **±3%** in each of its three
real weak controls. This provides a simpler finite member. Arbitrary
flavour growth and an interacting microscopic unitary compact Virasoro
CFT remain open.

## The seven-state bond

Use the physical basis `L0,L1,R0,R1,W,A,B`. On each bond include one copy
of the following matrix units and their adjoints. The common positive walk
amplitude defines the energy scale.

| Input | Output | Coefficient |
|---|---|---:|
| `W R_a` | `L_a W` | `−1`, both bits |
| `A R_a` | `L_a A` | `−(−1)^a`, both bits |
| `B R_a` | `L_a B` | `−1`, both bits |
| `W W` | `B A` | `+λ` |
| `W W` | `A B` | `−λ` |
| `A R1` | `B R0` | `g` |
| `R0 L1` | `R1 L0` | `τ κ` |

The on-site term is

```
o = ν (P_W+P_A+P_B) + Δ (P_A+P_B) + τ μ Q/2,
Q = 2(P_L1+P_R1) − P_A + P_B.
```

Split `o` symmetrically on bonds. The optional penalty is `K` times the
four diagonal `L_a R_b` projectors, with `K≥0`. At the stated point one can
set `K=0`. The parameters for a selected three-site cell are

```
Δ = 2−√2,   τ = λ²g²/16,   μ = 1/256,   κ = (8+i)/256.
```

Both `λ` and `g` are real and positive. All coefficients for a given
Hamiltonian are fixed as its ring grows. The all-W zero-port cell-length
choice for `ν` is the three-site selector value `0.487162579248253…`
from the prior exact density formula. The selection comparison at
`λ=0` has `τ=0` and requires `|g|<Δ` and ring length divisible by three.
Sector estimates at nonzero coupling require their own hypotheses. The
root calculation below holds in the equal-cell sector. [Prior exact
selector](../../unbounded_smaller_d_20261128/SELECTION.md)

Each transition preserves charge, head number, the number of `LR` defects,
and every frozen boundary indicator `[x_i∉L][x_(i+1)∉R]`. In particular
the boundary exchange keeps both letters' orientations. The literal table
can be materialized as a 49 by 49 matrix. The accompanying check inspects
all 980 directed transitions with their two external neighbours.
[Literal bond](corner_bond.py)

## Exact projection on every occupation sector

In a fixed legal cell with `n` bits the words are `L* H R*` with the
bits in their physical order. Vacuum head positions `j=0,…,n` have a
normalized payload-independent ground vector `v`. Use globally ordered
Jordan–Wigner fermions `f_(x,i)`, with the last orbital of cell `x`
immediately before the first of the next. A boundary has the `R,L` labels
required by the new rule precisely when the left cell's head has
`j<n` and the right cell's head has `j>0`. Compression to the
two-cell vacuum code therefore gives the operator identity

```
G† |R1 L0><R0 L1| G
   = (1−|v_n|²)(1−|v_0|²) f†_(x,n−1) f_(x+1,0).
```

All other occupations are spectators. The two orbitals are adjacent in
the global ordering, so their CAR product has the positive bit-swap sign.
The usual parity choice occurs at the periodic cut. At `n=1` the sine
clock gives visibility `1/4`. At `n=2`, `v=(1/2,1/√2,1/2)` gives
`p=9/16`. On the entire code the physical charge `Q/2` is the logical
number, so the new field contributes `μI` in single-particle units.
The total charge commutes with the full bond sum. Its contribution
is constant in each microscopic charge sector, including its charged
virtual states.

At zero field the right-conversion seven-state carrier is the prior
real equal-gap path. Multiplying an A-word by the crossed-bit parity
sends its conversion at position `i` to the CAR annihilator `f_i`;
the A component on the left end port carries that cell's total parity.
The equal port moduli cancel every nonscalar same-cell term at
`λ²g²` by the CAR anticommutator. If `H=2I−Adj(path_3)`,
`R=(H⊗I+I⊗H)^(−1)`, `x=R|2,0>`, then

```
T0_ij = −2 [(P_i⊗I)x]^T R [(I⊗P_j)x],
T0 = [[−4071/1404928, −1367/702464],
      [−12343/702464, −9/1024]].
```

Here `P_i` projects on the actual active clock position. These coefficients
are Gaussian on the full pair Fock space at this order. The new exchange
adds to the existing bottom-left entry and does not supply an arbitrary
logical matrix. The reference for the virtual term includes its separate
physical Fock derivation. [Real-carrier proof](../../unbounded_minimality_20261128/alternatives/N3_AUDIT.md)

## How the four roots arise

Write `T0=[[a,b],[c,d]]`, `β=p κ` and `E10=|1><0|`. The physical
single-particle matrix in an orthonormal code basis, in units of `τ`, is

```
T = T0+β E10,       h(k) = μ I + z T + conj(z) T†,       z=exp(ik).
```

First set `μ=0` and `β` real. For any real two-orbital `T0` with
`ad>0` and `b≠0`, the choice `β=−b−c` gives

```
det h(k) = 4[ad cos²(k)−b² sin²(k)].
```

Thus the real exchange alone creates four simple linear roots, with
absolute slope `4 √[ad(ad+b²)]/|a+d|`. The whole open interval
`|β+b+c|<2√(ad)`, excluding `β=b−c`, retains four simple roots. To see
this, the determinant is affine in `cos²(k)`, is positive at `k=0` and
negative at `π/2`. The physical matrix above has `−b−c=6855/351232`,
or `κ=2285/65856`, and the slope at this center is about `0.00934242 τ`.
Time reversal and the `π` shift leave coincident pair sums here.

At the dyadic chiral point the field shifts the filling and the
imaginary part of the same physical swap changes the phase of a single
matrix entry. For `t=tan(k/2)`, put `X=1−t², Y=2t, U=1+t²`,
`c'=c+p Re κ, i'=p Im κ`. The rational quartic is

```
U² det h = (μU+2aX)(μU+2dX)
           −[(b+c')X−i'Y]² −[(b−c')Y−i'X]².
```

Four disjoint sign changes exhaust the degree and establish simple roots.
They also rule out a root at `k=π`. The roots and physical signed slopes
at the exact dyadic point are

| Cell momentum | Slope divided by τ |
|---:|---:|
| −1.466754798 | −0.009845314 |
| −0.828293907 | −0.004473379 |
| 0.456817446 | 0.003864486 |
| 1.505721899 | 0.015071770 |

The slopes use `(d det h/dk)/tr h` at a simple physical zero. To certify
momentum separation, the code maps rational `t` to
`z=(1−t²+2it)/(1+t²)`. On `[u,v]`, the chord radius of its midpoint
image is at most `(v−u)/(1+min_|t|²)`, where the minimum is over the
bracket. Products of two unit phases accumulate at most the sum of the
individual radii. Rational lower square roots of the distances between
midpoint products then give these strict lower bounds over all 45
comparisons of distinct unordered pairs.

| Independent weak-control halfwidth | Closed subboxes | Pair-product chord lower bound |
|---:|---:|---:|
| Point | 1 | 0.2356581641 |
| ±2% in each of `μ,Re κ,Im κ` | 27 | 0.10000 |
| ±3% in each of `μ,Re κ,Im κ` | 64 | 0.03378 |

For the boxes, rational interval evaluation verifies opposite signs at the
two ends of each of four initial brackets throughout the full box. Each
subbox retains only refined endpoints with common strict signs. The unit
circle estimates above then apply to all parameters in that subbox. These
are componentwise certificates at fixed `T0,p`. Their widths give
sufficient tolerances for the weak block. The intrinsic physical phase is
`atan(1/8)≈0.12435` radians.

## Operator and coefficient comparison

The November 28 nonresonant two-flavour seed used a matched complex swap
on two different supports `LL,RR` and separate uniform and left fields.
The present bond uses one `RL` swap support and the conserved uniform
charge. Its three independent weak real controls replace four. It has
10 Hermitian transition supports (20 directed off-diagonal matrix units),
versus 11 (22) in that seed. Resolving each complex swap into two real
Hermitian quadratures gives 11 versus 13 off-diagonal Hermitian monomials.
Both bonds use five generically occupied on-site projector supports and
optionally four illegal-pair projectors. With `K` variable, the new tied-walk
family has eight independent real parameters after removal of the common
walk scale, counting `ν,Δ,K,g,λ` and the three weak controls. Fixing `K=0`
removes one.

In the real quadrature basis, the new weak generator magnitudes are
`(1,8,1)/256` after removing `τ`. Resolving the charge into individual
on-site projector corrections includes `±1/512` on A and B, so the
literal weak coefficient spread is 16. The corresponding spread reported
for the previous seed is about 133.54. If one records a complete complex
matrix-unit coefficient by its modulus, the new ratio with the weak
head corrections is `2√65≈16.12`, versus about 2.04 in the previous
seed. This basis dependence matters when comparing simplicity. The prior
point had a larger certified pair chord (`0.26483`) and a smaller slowest
leading slope (`0.00075613 τ`). Its published box used absolute halfwidth
`10⁻⁶`, with different coordinates. Neither certified box is an optimal
region. [November 28 comparison](../../unbounded_smaller_d_20261128/compression_rules/README.md)

For the whole microscopic bond the additive weak head terms combine with
`ν+Δ` on those same projectors. For `K=0`, the three-site `ν` above,
and sufficiently small positive `g,λ`, a one-sided representative for
the on-site terms has largest real-quadrature coefficient
`ν+Δ+τ/512` and smallest nonzero coefficient `τ/256`. The ratio is
`256(ν+Δ+τ/512)/τ` after removing an irrelevant site constant and
telescoping bonds. Its leading scale is still inverse
`λ²g²`. The finite root and box results do not bound the thermodynamic
many-cell elimination or the interacting infrared.

## Scope and reproduction

The two-bit construction gives a finite leading example compatible with
a conditional total unitary compact Virasoro `c=2`. Matching, dressed
velocities and momentum margins, and infrared stability remain necessary
to infer a microscopic CFT. The neighbouring all-length zero-field
restriction applies to a different reflection-Gram carrier. Its proof and
the standalone corner bound are in [the signed-exchange note](SIGNED_CORNER.md).

Run the two standard-library checks from the repository root.

```sh
python3 contrib/d7_clock_variants_20261129/route/corner_bond.py
python3 contrib/d7_clock_variants_20261129/route/corner_seed.py
```

The interval calculation takes about 0.6 seconds locally. It reuses the
prior rational three-by-three-path inversion and writes its results to
standard output. The 49 by 49 matrix constructor in the first script
requires NumPy. The [reference output](corner_seed.json) records the
exact input fractions and the numerical physical slopes. GPT-6.2 Astra
Max researcher `/root/d7route` derived the variant and certificate.
Team C's dedicated auditor independently checked the physical Fock
projection and signs; its separately generated records are under
[audit](../audit/). No cluster job was used for these small calculations.
