# Exact two-cell interaction coefficients

The port has opposite unit amplitudes into AB and BA. Remove its
factor λv₀². The resulting source S satisfies S†S=2I on every payload
occupation. Let A be the positive bare two-active-head operator,
R=A⁻¹, and C the unit conversion, with norm at most two. For each
species and bit pattern, A is a signed copy of the square-grid
operator with diagonal 4 and unit negative links. At scalar mass two
its inverse is rational. The integer grid implementation keeps the
prefix signs of the physical A walk in each word.

The return energy is −λ²v₀⁴ S†(A+gC)⁻¹S. Subtract the scalar at g=0
and divide by t₀=λ²v₀⁴g². In these units the result has expansion

    K₂ + g² K₄ + T,
    K₂ₘ = −[(CR)ᵐS]† R [(CR)ᵐS].

Each conversion flips the parity of the number of A heads. Both source
channels have one A head. This removes every odd term. The exact even
resolvent identity after K₄ gives −eI≤T≤0 on **the complete Fock
space**, where for d₀≤2Δ and 2|g|<d₀ we can use

    e = 2 g⁴ (2/d₀)⁶/(d₀−2|g|).

The physical backgrounds are quadratic in the W ground code at this
port order. Define the interaction as the remainder after subtracting
the vacuum scalar and the vacuum-normal-ordered one-body lift. In
occupation q≥1 the corresponding tail is
Tq−dΓq(T₁)+(q−1)T₀I. Its norm is at most qe by the one-sided norm
bounds on T. The vacuum tail after normal ordering is zero.

For n=3 and n=4 the integer calculation checks every matrix element
of K₂ against a quadratic lift and every matrix element of K₄ against
the sum of its scalar, quadratic and two-body lifts. The filled
payload gives a positive eigenvalue s of the two-body part Q₄.
Symmetric fraction-free elimination proves both sI+Q₄ and sI−Q₄
positive semidefinite on **every occupation**. Positive pivots give a
positively rescaled Schur complement, and a zero pivot must have a
zero residual row. Consequently the norm is exactly s. The recorded
integer divisibility and ranks check each step. [Grid and Fock
reconstruction](fock_enclosure.py) · [Semidefinite certificates](quartic_norm.py) ·
[Exact fractions and sector ranks](data/retuned/norm.json).

| n | Exact full-Fock norm of Q₄ | Decimal |
|---:|---|---:|
| 3 | 1934329762522439 / 20872209600000000 | .0926748916186832 |
| 4 | 18202421719645426590247 / 107131926330032947200000 | .169906603411299 |

Thus the full interaction norm of the finite-g coefficient in t₀ units
lies between max(0,g²s−2ne) and g²s+2ne. The numerical all-orders
resolvents give an independent point estimate inside each interval.
The n=3 calculations use d₀=3/4 and the n=4 calculations use d₀=1/2.

| n | g | Rigorous full interaction norm in t₀, outward rounded | Numerical norm in t₀ |
|---:|---:|---:|---:|
| 3 | .0001 | [9.26173e−10, 9.27325e−10] | 9.26749e−10 |
| 3 | .001 | [8.69060e−8, 9.84438e−8] | 9.26752e−8 |
| 4 | .000001 | [1.6990647e−13, 1.6990674e−13] | 1.6990660e−13 |
| 4 | .00001 | [1.6989349e−11, 1.6991972e−11] | 1.6990660e−11 |
| 4 | .00003 | [1.5280976e−10, 1.5302213e−10] | — |
| 4 | .0001 | [1.6859535e−9, 1.7121785e−9] | 1.6990661e−9 |

At g=.0001 the common density retuning leaves this interaction
unchanged. Combining the exact interaction enclosure with the certified
retuned slowest slope gives **22.985 < ‖interaction‖/vₘᵢₙ < 23.344**.
The numerical full-Fock ratio is 23.16437. Both use cell momentum.
At the unretuned g=.00003 the lower interaction bound already exceeds
the original smallest slope by a factor greater than two, even though
the vacuum one-body symbol at this g still has eight simple roots.
These are local operator-norm comparisons. They do not measure the
strength of an individual infrared process. [Exact retuned
slopes](finite/retuned_n4_result.json) · [Full physical-word
resolvent](data/four_full/full_conversion.json).
