# An exact determinant contact heat kernel and a controlled finite-size tail

2026-11-28. Independent derivation by `/root/response_theory`, OpenAI Codex,
`gpt-6-astra`, reasoning `max`, following the formula proposed and implemented
by `/root/response_compute`. The dedicated `/root/response_auditor` compares
the formula and sector gaps with an independently constructed gap Hamiltonian.
This is agent review, not human review. The previously published balanced
source proof files are unchanged.

**[Proved finite-volume identity; bounded numerical validation]** The entire
momentum-resolved imaginary-time contact response is a roots-of-unity filter
of `L=2N` determinants of size `N`. There is no particle-hole truncation.
Integrating this kernel would give the desired susceptibility, but the present
double-precision implementation is unreliable at large imaginary time even
for `N=4,6`. A separate certified minimum-energy subset recurrence supplies
finite-sector gaps and hence a positive tail bound. No `N=20` susceptibility,
uniform local-response bound, or improved thermodynamic selector is claimed.

## 1. Definitions and exact normalization

This concerns the free gap bath of the original markerless mobile model,
with even `N=V` and `L=2N`. Keep the susceptibility convention

```
x_0 = (A_0-alpha_N)Omega,
gamma_N(q) = N <x_0,(H_ch-E_0)^(-1)_perp Pi_q x_0>.
```

Here `Pi_q` projects onto material translation momentum `q`; the sign
convention for momentum does not affect this real, inversion-symmetric
contact response. Define its positive heat kernel

```
K_l(tau) = N <x_0,exp[-tau(H_ch-E_0)] Pi_(q_l) x_0>,
q_l = 2pi l/N,  l=0,...,N-1,  tau>=0.
```

Then, at each fixed finite volume,

```
gamma_N(q_l) = integral_0^infinity K_l(tau) d tau,
K_l(tau)>=0,
(1/N)sum_l K_l(0) = alpha_N(1-alpha_N).                (1)
```

The last identity follows from `A_0^2=A_0` and gives an immediate
normalization check. There is no factor of two in (1). The exact canonical
`q=0` channel remains distinct from a limit along nonzero momenta.

Write the `L` Bethe integers, shifted one-particle momenta, and energies as

```
I_k = k-(L-1)/2,    k=0,...,L-1,
p_k(l) = [2pi I_k+q_l]/L,
epsilon_k(l) = -2t cos p_k(l).
```

An `N`-element subset `S` belongs to momentum `q_l` precisely when

```
sum_(k in S) I_k = l mod L,
sum_(k in S) k = r_l mod L,
r_l = [l+N(L-1)/2] mod L.                              (2)
```

The numerator `N(L-1)` is even because `N` is even; no half-integer residue
is rounded in this filter. At `l=0`, the ground subset is
`S_0={N/2,...,3N/2-1}`. Its momenta and total energy are

```
p_a^0 = 2pi[a-(N-1)/2]/L,   a=0,...,N-1,
E_0 = -2t sum_a cos p_a^0.
```

The prior exact Bethe determinant derivation gives the contact matrix and
normalization

```
M_(a,k)(l) = sum_(y=1)^(L-2) exp[i(p_k(l)-p_a^0)y],
C = N L^(N-1),
<S,l|A_0|Omega> = det M_S/C,                           (3)
```

up to an irrelevant state phase. The omission of `y=0` is the contact
projector; `y=L-1` was already omitted in the gap-coordinate determinant.
The two omissions are essential. Equation (3) includes all admissible
subsets on the shifted grid at nonzero momentum.

Consequently the uncentered kernel is

```
K_l(tau)+1_(l=0) N alpha_N^2
 = [N exp(tau E_0)/C^2]
   sum_(|S|=N, sum S=r_l mod L)
         |det M_S|^2 exp[-tau sum_(k in S)epsilon_k(l)]. (4)
```

The subtraction is exactly `N alpha_N^2`, only at `l=0`. It is not a
removal of a small-nonzero-momentum hydrodynamic channel.

## 2. Cauchy-Binet and the roots filter

Let `z_s=exp(2pi i s/L)` for `s=0,...,L-1`. Cauchy-Binet applied to an
`N by L` matrix and its adjoint gives

```
det[M diag(exp(-tau epsilon_k) z_s^k) M^*]
 = sum_(|S|=N) |det M_S|^2
                   exp[-tau sum_(k in S)epsilon_k] z_s^(sum S).
```

Multiply by `z_s^(-r_l)` and average over `s`. Orthogonality of the `L`
characters imposes exactly (2), proving (4) with the subset sum replaced
by `L` determinants. This is finite algebra: there is no low-energy
approximation, long-wavelength substitution, or truncation of the shifted
Bethe grid.

For the implementation set `W=M/L` and distribute `exp(tau E_0)` among the
`N` factors in each determinant. The exact final formula is

```
K_l(tau) = (L^2/N)(1/L) sum_(s=0)^(L-1) z_s^(-r_l)
   det[ W diag(exp[-tau(epsilon_k-E_0/N)] z_s^k) W^* ]
   - 1_(l=0) N alpha_N^2.                             (5)
```

The prefactor follows directly from
`N L^(2N)/C^2=L^2/N`. This verifies the normalization in
`compute/determinant_time.py` independently. Absorbing `E_0/N` avoids an
unnecessary separate product of extremely large and small scalars; it
does **not** cure determinant conditioning or character-sum cancellation.

For a fixed `q,tau`, straightforward evaluation uses `L` matrices of
size `N`, polynomial arithmetic cost, and can use `O(N^2)` working memory
when the character sum is accumulated sequentially. It replaces an
exponential-size explicit subset sum. This arithmetic observation is not
a bound on the bit precision or imaginary-time interval needed for a
specified susceptibility error.

## 3. Bounded validation and the observed failure

All numerical checks in this section set `t=1`; their quoted times are
`t*tau` in general energy units.

`compute/determinant_time.py` compares (5) with the complete Bethe sum at
every momentum for `N=4,6`. It keeps every admissible subset, including
those differing from the ground Bethe integers in more than two places.
The source, raw rows, package version, and hash are in
`compute/determinant_time.py` and `compute/determinant_time.json`.

The recorded double-precision maximum absolute error for
`tau in {0,1/4,1,4}` is `3.03e-14`. That is a short-time formula validation,
not an accuracy guarantee for the integral in (1). At `tau=16` the maximum
absolute error grows to `4.21e-5`, already on these tiny systems. In the
most conspicuous case, `N=6,q=pi`, the positive complete-sum kernel is
about `1.4345e-17`, while the filtered calculation returns about
`4.2018e-5-1.3463e-6 i`. Negative real values also occur in other channels.
These errors cannot be hidden by dropping the imaginary part or clipping
the answer to zero.

A second tiny check in `compute/determinant_heat.py` integrates the filtered
formula only over `[0,4]` and adds the tail calculated from the **complete
tiny spectrum**. Across all `N=4,6` momenta the result agrees with the
auditor's independent gap-coordinate susceptibilities within `8.61e-15`.
This checks the integral normalization. It is not a scalable evaluation
of the infinite-time integral, because its tail still uses explicit
spectral enumeration. The quadrature error reports are floating-point
diagnostics, not outward error certificates.

Three distinct mechanisms require control:

1. The weighted Gram matrices in (5) become poorly conditioned as the
   imaginary-time weights separate. A finite determinant can be evaluated
   from matrix entries whose dominant components are nearly linearly
   dependent. Dividing `M` by `L` and distributing `E_0` do not remove this.
2. The character filter cancels contributions from wrong-residue subsets.
   Such subsets can have a lower energy than every state in the selected
   physical momentum sector, so the relative cancellation worsens
   exponentially with imaginary time.
3. At `q=0`, the connected response is obtained by subtracting the fixed
   ground contribution `N alpha_N^2`; this loses further relative accuracy
   as the true connected kernel decays.

The separate conditioning diagnostics in `compute/determinant_heat.json`
make the distinction visible at `N=6,tau=16`: at `q=pi`, the estimated
largest matrix condition number is `5.39e16` and character-filter
amplification is `3.20e14`; at `q=0`, character-filter amplification is
approximately one, but ground-subtraction amplification is `7.78e15`.
These are diagnostics using the known tiny spectral sum in the denominator,
not certified large-volume condition bounds.

For example, on the shifted `N=6,q=pi` grid, the two unrestricted filled
subsets `{2,...,7}` and `{3,...,8}` have residues 3 and 9 modulo 12, while
the required residue is zero. Their energy excess over `E_0` is
`0.263304995... t`. The selected-sector gap is `2.263304995... t`.
Thus low-energy wrong-residue contributions must cancel even though they
decay two units of `t` more slowly than the allowed leading energy.
This is a concrete source of long-time numerical sensitivity. The actual
kernel remains a positive spectral sum; its positivity is obscured by
the determinant/filter representation, not lost by the model.

An adaptive-precision implementation must demonstrate precision stability
of the individual determinants **and** their filtered connected sum.
Agreement at a few times, a small imaginary residual, or positivity after
clipping is insufficient. Reliable time quadrature and a separate tail
bound are also necessary. None has yet been validated for a compatible
`N=20` calculation.

## 4. Certified finite-sector gaps and a positive tail bound

Let `delta_l>0` be any lower bound for the excitation energies in sector
`q_l`, excluding the unique bath ground state when `l=0`. It need not be
the smallest energy carrying nonzero contact form factor; including states
with zero weight only weakens the bound. Positivity of the complete
spectral representation gives, for `tau>=T`,

```
K_l(tau) <= exp[-delta_l(tau-T)] K_l(T),
integral_T^infinity K_l(tau) d tau <= K_l(T)/delta_l,
integral_T^infinity K_l(tau) d tau
                   <= K_l(0) exp(-delta_l T)/delta_l.   (6)
```

If a numerical calculation encloses `K_l(T)` by an upper endpoint `U_l(T)`,
then `U_l(T)/delta_l` is a valid tail budget. Substituting an uncontrolled
floating-point value into (6) is not a certified tail estimate. This
distinction is especially relevant once the failures in the preceding
section have started.

A minimum-energy subset recurrence computes the sector gap without
constructing the many-body matrix. Process the momentum labels
`k=0,...,L-1`. A state records the selected cardinality `m`, the residue
`r` of their sum modulo `L`, and, at `l=0`, a Boolean flag `b` that a label
outside `S_0` was selected. Its minimum energy obeys

```
D_(k+1)(m,r,b) <= D_k(m,r,b)                          [skip k],
D_(k+1)(m+1,r+k mod L,b or (k not in S_0))
                         <= D_k(m,r,b)+epsilon_k      [select k].
```

Each new entry is the minimum of all its candidates; initialize only
`D_0(0,0,0)=0`. At the end use `(m,r)=(N,r_l)`, and require `b=1` when
`l=0`. Since both the chosen subset and `S_0` have cardinality `N`, this
flag excludes precisely the one ground subset. At `l!=0` no exclusion
flag is needed.

The recurrence has `O(N L)` states per step and `L` steps. With outward
energy intervals, taking the minimum of candidate lower endpoints and
the minimum of candidate upper endpoints encloses the true minimum even
when branches overlap. Subtracting an enclosure of `E_0` gives a certified
finite-sector gap whenever the resulting lower endpoint is positive.

The new standard-library check

```sh
python3 contrib/unbounded_d10_numerics_20261128/theory/heat_kernel_gaps.py
```

uses the existing rational cosine-enclosure code **read-only**, evaluates
only `N=4,6`, and compares the recurrence with complete subset enumeration.
All ten minima agree exactly as rational intervals. Runtime is about
`0.012` seconds; exact endpoints are in `theory/heat_kernel_gaps.json`.
The auditor separately compares every sector with translation-character
blocks of an independently built gap Hamiltonian: sector dimensions agree,
and floating eigenvalue differences are below `1.20e-14`
(`audit/sector_gap_audit.py` and `.json`). The interval recurrence supplies
the enclosure; the dense check independently audits its identification.

| N=V | l | delta_l/t, approximately |
| ---: | ---: | ---: |
| 4 | 0 | 3.061467458921 |
| 4 | 1,3 | 1.601742074094 |
| 4 | 2 | 2.397824734759 |
| 6 | 0 | 2.070552360820 |
| 6 | 1,5 | 1.060741757105 |
| 6 | 2,4 | 1.930012243872 |
| 6 | 3 | 2.263304995175 |

These are finite-volume sector gaps, not a positive gap uniform in `N`.
They avoid charging the whole resolvent to a coarse full-spectrum lower
bound when the momentum is known. Equation (6) is proved at any fixed
volume where such an enclosure is available; a full susceptibility
computation still needs controlled kernel evaluation and time integration.

## 5. What this route could resolve next

The useful next algorithmic target is a precision-controlled evaluation
of (5), joined to (6), reproducing the already known `N=4,6` complete
susceptibilities **without** an explicitly enumerated spectral tail, and
then an independently available `N=10` or `N=12` response. Only after
those checks should it be used at compatible `N=20`
for period-10 harmonics or a bulk-subtracted selector calculation.

The new balanced source theorem requires a uniform local susceptibility
bound, rather than period-10 harmonic upper bounds, for its one-sided
second-cumulant estimate. Formula (5) offers a way to investigate that
quantity without constructing exponentially many gap states. A finite
list of values would still not prove the required supremum, and this
free-bath calculation cannot replace the remaining higher connected
microscopic remainder. The original quantum clocks, zero-port sector
conditions, and absence of a microscopic unbounded-central-charge theorem
remain unchanged.
