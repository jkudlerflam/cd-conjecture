# Physical inputs and peer-team interface

The unbiased four-flavour clock has probabilities
`w=(1/12,1/4,1/3,1/4,1/12)`. With positions indexed from zero, the source
is `(n,0)`. The available physical control profiles are

```
p = (11/12,2/3,1/3,1/12)
ell = (2/3,1/3,1/12)
r = (1/12,1/3,2/3)
M_ii = mu + eta p_i
M_(i,i+1) = kappaL ell_i + kappaR r_i
```

The lower diagonal is the complex conjugate. All more distant entries
vanish. The carrier has common mass `a=Delta+2cos(pi/(n+2))`, with
`Delta>0` and sufficiently small conversion. Its pair resolvent uses
`H=aI−Adj(path_(n+1))`. The orthonormal leading symbol is
`M+T exp(ik)+T^T exp(-ik)` in units `tau=lambda² g² w_0²`. At n=4,
`tau=lambda²g²/144`. Physical eigenvalue slopes below use cell momentum.

The independent-swaps bond has seven physical states and eleven
Hermitian off-diagonal transition supports. The audited finite members below use precisely these control profiles.

## Eight-crossing n=4 candidate for immediate reproduction

`candidate4_initial.json` fixes mass 2 and all six physical couplings
as terminating decimals. Its weak energy unit is lambda²g²/144. The physical masses are Delta=2−sqrt(3) and a=2.

For n=5, exact control weights belong to Q(t), with
`t=2cos(2pi/7)` the positive root of `t³+t²−2t−1`. Set `C0=2,C1=t`
and `C_(j+1)=t C_j−C_(j−1)`. Then `w_j=(2−C_(j+1))/14`.

**Independent exact result now available.** `audit/certificate_n4_first.json`
certifies the tuple in `candidate4_initial.json`. Its degree-eight
polynomial has Sturm variations 8 and 0 at negative and positive infinity,
with a constant final remainder. There is no root at k=π. Minimum root
chord exceeds 0.5572754, all 36 pair products have chord separation
above 0.01911280, and every physical slope has magnitude above 7.16444e-11
in tau per unit cell momentum. The literal bond signs and weak-field
map are recorded in README.md for the microscopic team.


## Eight crossings at n=5

[audit/input_n5_eight.json](audit/input_n5_eight.json) is the literal physical
source at carrier mass two. In the same order as the n=4 table, the six
controls are (0.0862148640648242, −0.117860153306345, 0.0493212754671494,
0.0000000107744638318496, 0.010883557778131, −0.00000000603369974583578).
The normalized energy unit is lambda²g²w₀² for the six-site cell.
The [independent cubic-clock certificate](audit/certificate_n5_eight.json)
proves exactly eight simple real crossings. The remaining two roots of
the degree-ten polynomial are nonreal in the Cayley chart. The minimum
root chord exceeds 0.5711870, all 36 pair products are separated by
more than 0.010069355, and each normalized absolute physical slope
exceeds 7.3319505e-10. The weak complex-amplitude and real-quadrature
spreads are 7.92 and 1.43e7. A separate [mass-1.89 tuple](audit/input_n5_partial.json)
has exactly six crossings, with pair chord above 0.04389005 and minimum
absolute slope above 1.314461e-8.

For a simpler n=5 mass-two input use the five nonzero quadratures
μ=.011504769, η=−.068377699, κL=−.014628901, κR=−.059600754+1e−8 i.
It has eight simple crossings, a minimum pair chord above .014893478,
a minimum physical slope magnitude above 5.204566e−10 and weak
real-quadrature spread 5,960,075.4. All eight crossings are in the
second-highest band. [Literal input](audit/input_n5_one_chiral.json) ·
[Certificate](audit/certificate_n5_one_chiral.json)

For perturbative comparison at n=4, all 16 certified arc endpoints
of the primary mass-two tuple have an absolute normalized eigenvalue
guard above 1.07772336e−13. The full seven-variable box preserves
eight roots and pair chord above 0.0113003. [Exact guard and physical
widths](ROBUSTNESS.md)

The fixed-mass neighbourhood of the first n=5 eight-root tuple gives a
quantitative exclusion. Change the four actual real coefficients
(μ+η, μ, Re κL, Re κR) independently by up to .021963774 in tau units
and take either imaginary exchange arbitrarily. Throughout this region
ten unit roots would violate |Re tr(T⁻¹ M)|≤10. This leaves other real
control regions and carrier masses available. [Exact box](continuation/trace_exclusion.json) · [Independent check](audit/trace_box_check.json)

## Ten crossings on the same seven physical states at n=6

**[Independently certified.]** Use carrier mass a=2.036580773717873,
μ=.0757138454526473, η=−.01417061978855009,
κL=.058813128188646854, and κR=.004143871117145559+10⁻¹⁴ i.
These are exact terminating decimals in the same physical background
units. For the seven-site cell the clock probabilities are
(2−√2, 2, 2+√2, 4, 2+√2, 2, 2−√2)/16 and τ=λ²g²w₀².
Take Δ=a−2cos(π/8). The unchanged walk, port, conversion and swap
orientations are in [LITERAL_MEMBERS.md](LITERAL_MEMBERS.md).

Two real projective charts of the degree-twelve Cayley polynomial give
**ten simple zeros in the lowest physical band**. The two other roots
are nonreal in the Cayley coordinate. The 55 unordered momentum-pair
products have minimum chord greater than .00063478343. Root chord
exceeds .30904872, and each normalized physical slope magnitude exceeds
1.3166301e−16. The real quadrature spread is 7.57139e12. Setting the
imaginary swap to zero leaves ten roots and gives five coincident
opposite-momentum products. [One-phase source](audit/input_n6_chiral.json) · [One-phase certificate](audit/certificate_n6_chiral.json) · [Full 78-product modular check](algebra/n6_discriminant_chiral.json) · [Reciprocal source](audit/input_n6_pilot.json)
· [Reciprocal proof](audit/certificate_n6_pilot.json) · [Six-flavour checker](audit/algebraic_n6.py)

### Removing an entire exchange at n=5

At a=1.8785271086641, take μ=.379273288039976, η=.298930218585108,
κL=.654841381340062+10⁻⁷ i and **κR=0**. Eight lowest-band
zeros remain, with root chord >.7327167, minimum pair-product chord
>.00048505669 and minimum normalized physical slope magnitude
>1.5350318e−9. There are ten Hermitian transition supports. The three
remaining literal weak magnitudes have ratio 1.78817. The four nonzero
real weak quadratures have ratio 6.78204e6. [Literal input](audit/input_n5_one_swap.json) · [Independent exact certificate](audit/certificate_n5_one_swap.json)

The [shorter five-flavour deletion](audit/input_n5_one_swap_short.json)
has mass 1.87853, μ=.379245201, η=.298914441,
κL=.654798026+10⁻⁷ i and κR=0. The ten transition supports give eight
certified roots with pair chord >.0068452910 and minimum normalized
slope magnitude >8.7298644e−10. The three weak magnitudes have spread
1.78819. [Independent certificate](audit/certificate_n5_one_swap_short.json)

A second certified five-pair n=6 branch has mass near 2.5665254482
and one imaginary RR amplitude of 1.5e−19. Its ten crossings are
all in the second-lowest band, with 55-product margin >.00088026056668
and minimum normalized physical slope >4.34825835e−21. The two
nonreal Cayley roots remain outside the physical momentum line.
[Exact input](audit/input_n6_high_mass.json) · [Certificate](audit/certificate_n6_high_mass.json)

## Closing n=6 coefficients for microscopic follow-up

At the mass and real coefficients in the first n=6 source above, choose
**Im κL=−8.35e−12 and Im κR=+9.52e−13**. Both generators use existing
exchange supports. This gives five independently certified Fermi pairs
in the lowest band, root chord >.19000985, 55-product chord >.0081789918,
and minimum normalized absolute physical slope >7.6479634e−17. The
weak real-quadrature spread is 7.95314e10, a 95.2-fold reduction from
the one-phase reference, and the weak matrix-unit magnitude spread is
18.2713. The alternative phases (−9.83e−12,+1.12e−12) give a 112-fold
reduction with narrower momentum and slope margins.
[Exact balanced inputs](audit/input_n6_balanced.json) · [Two-chart certificate](audit/certificate_n6_balanced.json) · [All complex pair products](algebra/n6_discriminant_balanced.json) · [Conditioning and one-phase exclusions](PHASE_HIERARCHY.md)
