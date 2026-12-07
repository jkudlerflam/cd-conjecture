# Eight-bit physical source convention

For the original d=7 chain take a nine-site cell and common carrier
mass a>sqrt((5+sqrt(5))/2). The normalized eight-bit symbol is
M+zT+z⁻¹Tᵀ. The physical energy unit is τ=λ²g²w₀², given unit
walk strength. Scale cell-momentum group velocities by 9τ for
microscopic site coordinates. With s=sqrt(5), the unbiased clock is

    40w = (3−s, 5−s, 3+s, 5+s, 8, 5+s, 3+s, 5−s, 3−s).
    p_i = sum_{j>i} w_j,  ell_i=p_{i+1},  r_i=1−p_i.
    M_ii = μ + η p_i,     M_(i,i+1) = κL ell_i + κR r_i.

Each input JSON gives a, μ, η, κL and κR as exact decimal strings
(the latter two each use real and imaginary parts). The two physical
fields are τ(μ+η) and τμ on L1 and R1. K=0 and the WR1 projector
is absent. The direct seven-bit source mass 1.88619 falls below the
eight-bit carrier threshold. At a=1.90892, retaining its four weak
controls gives two physical zeros.

## Eight-bit five-pair witness

The [literal source](flows/near_pole_five.json) fixes a=1.90211303268,
μ=.014171091705684534, η=−.02456164315898429,
κL=−.006380033676613778 and κR=.012573238079465454+3e−10 i.
A direct 2304-bit physical-grid certificate gives ten simple crossings,
five of each sign. Six are in ordered band 5 and four in band 6
(one-based indices). Across all 55 unordered pair sums the minimum
unit-circle chord exceeds .00334357723635. The minimum physical
cell slope exceeds 6.3422265421e−10 in τ units. The positive carrier
gap is only about 8.97e−11. [Exhaustive certificate](witnesses/near_pole_grid.json)

## Ordinary-gap alternative

The [short literal eight-bit input](branches/ordinary_short.json) has
a=2.205962, L1=0.0001270807490226 and R1=−0.0001443748135869
in τ units. The swaps are κL=0.00006232752226248 and
κR=−0.0001086787711819+5e−16 i. Ten crossings are in ordered band
4. The gap exceeds .3038489, minimum pair chord exceeds .00506041408,
and minimum normalized slope exceeds 5.33242196e−16.
[Independent rational certificate](audit/short_rational.json) · [Full physical grid](audit/short_grid.json)

At the exact real background of the first input and the exact long
ordinary-gap background, all imaginary LL/RR choices give fewer than
twelve roots. The necessary inequality and full-plane proof are
available for comparison with added physical controls.
[Long input](branches/ordinary_five.json) · [Six-pair obstruction](algebra/README.md)

## Wider pole gap and faster ordinary-gap inputs

| Exact parameters | Carrier gap | Ordered bands, using one-based indices | Minimum normalized slope above | Minimum among 55 pair chords above |
|---|---:|---|---:|---:|
| [Raised-gap mixed-band input](flows/raised_gap_five.json) | 1.7409692e−8 | 6 crossings in band 5, 4 in band 6 | 3.3378713210e−11 | .00832761809645 |
| [Faster ordinary-gap input](branches/faster_short.json) | .1548556081 | 10 in band 6 | 1.87361893998e−14 | .00108853062242 |

The raised-gap input uses a=1.90211305, κL=−.00638118265 and
κR=.01257799106+1e−11 i. The faster ordinary input uses
a=2.0569686407 and both imaginary swaps. All literal digits are in
the linked files. Both inputs passed two separate physical audits.
The full imaginary-swap plane at the faster ordinary background also
excludes twelve roots. [Audit table](audit/README.md) · [Faster-background plane](branches/faster_exclusion.json)
