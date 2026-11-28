# Full finite-g channel check for Team D's resolvable diagnostic

2026-11-28. **[Numerical local invariant-sector calculation; independently
reproduced by the channels worker from the literal two-cell Hamiltonian.]**

At Team D's proposed n=2 point

    q=.5, w=.8, D=1, Delta=.5, g=.1, t_d=.01,
    chi=2.5e-9,    h_L=lambda^2 chi,    lambda=.1 or .05,

with the matched phases, the exact finite-g second-port coefficient has
four simple roots in its vacuum-extracted quadratic part. These values
violate the hypotheses of the existing q<=1/4,w<=1/2,Delta=3 selector
schedule. They are a diagnostic in the exactly invariant cell sector,
not a proved selected microscopic ground sector or a CFT member.

The extraction uses `K2(field_scale=0)` and adds the onsite readout once
per cell. Adding that field to each two-cell edge and then summing both
onsite edge blocks would count it twice. The independently rebuilt U
and one-body matrix agree with [the matching worker's data](../matching/d_team_point.json)
to identical floating-point results.

All coefficients below multiply lambda^2. The four finite-g quadratic
roots and signed slopes are

| a | k_a | slope / lambda^2 |
|---:|---:|---:|
| 0 | -2.607978032070 | -4.73713793183e-9 |
| 1 | -0.590864332852 | -5.18220831107e-9 |
| 2 | 0.644167095692 | 5.18069641690e-9 |
| 3 | 2.553703304937 | 4.73840198783e-9 |

The full quartic operator norm divided by the smallest one-body speed is
`1.22070194357`. Direct projection onto physical Fermi vectors gives a much
smaller **forward-only** relative Gaussian matrix norm,

    ||V0^(-1/2) E_forward V0^(-1/2)|| = 0.0344032105357.   (1)

Equation (1) does not include the filled-sea self-energy, lambda^4 connected
terms, or subsequent RG. It demonstrates why the full Fock operator norm
is too coarse to diagnose the forward sector at this particular point.

There are exactly three nonforward quartics with four distinct chiral
branches. Their actual momentum margins and coupling ratios are:

| outgoing <- incoming | momentum mismatch modulo 2pi | abs(Gamma)/v_min | abs(Gamma)/(2pi v_min) |
|---|---:|---:|---:|
| (0,3) <- (1,2) | 0.107577489973 | 0.0382759550 | 0.00609180744 |
| (0,1) <- (2,3) | 0.113527458370 | 0.0892314642 | 0.01420162861 |
| (0,2) <- (1,3) | 2.356535398717 | 0.1064922397 | 0.01694876635 |

The first coefficient in the saved branch gauge is

    Gamma_(03;12)/lambda^2
       =1.8102238025510846e-10 +1.0358013322501035e-11 i.   (2)

At lambda=.1 this is magnitude `1.81318478356e-12`, while the separate
actual readout-square contribution has magnitude `7.85545e-25`. The
smaller readout term is retained in the saved output; no chemical-field
replacement was made. The physical smallest cell velocity is
`4.73713793183e-11` at lambda=.1 and one quarter of this at lambda=.05.
The corresponding site velocity is three times the cell velocity.

The strict pair-sum margin including repeated indices is much smaller,
`delta4=0.00594996839761`, but its closest comparison is `(3,3)` versus
`(1,1)`. Both repeated derivative-free wedges vanish by Fermi statistics.
The associated neutral integer vector has squared norm 8, so its free
bosonic dimension is 4, not 2. Losing a sufficient strict repeated-pair
margin therefore does **not** demonstrate a marginal pair-transfer
instability. Distinct pairs sharing one branch instead give
density-assisted bilinears and are governed by distinct-point momentum
differences; those channels are included in the complete saved table.

The matching worker's one-step Hartree-Fock calculation changes individual
roots noticeably, while retaining an opposite-pair mismatch near
`0.106626877`. This is a separate finite-order observation, not proof that
the fully dressed mismatch survives. The pair-channel calculation above
uses the finite-g **vacuum-extracted** quadratic reference and is not
silently evaluated on Hartree-Fock-shifted vectors.

[check_dpoint.py](check_dpoint.py) independently rebuilds the literal
2,448-state K2 and projects the full finite-g quartic, rather than using
only its g^4 coefficient. The measured runtime was about 0.03 seconds.
The full coefficient matrices, source hashes, physical lambda trials and
all fifteen different-pair channels are in
[dpoint_checks.json](dpoint_checks.json).

This point is useful for a resolvable finite-coupling test. Its moderate
direct forward matrix and nonzero marginal momentum margins do not
settle the remaining three-cell connected terms, the auxiliary-state
residual, sector selection, or compact-CFT identification.
