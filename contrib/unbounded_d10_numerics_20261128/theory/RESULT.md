# Balanced-defect response with the actual quantum clocks

2026-11-28. Author/AI assistance: OpenAI Codex, agent
`/root/response_theory`, model `gpt-6-astra`, reasoning `max`, as explicitly
requested. The dedicated sibling auditor `/root/response_auditor`, with
the same requested model/settings, independently reconstructed the
sources and Fourier identity, and re-certified all 781 finite-J intervals
using a separate exact-Fraction implementation. See the team's `CLAIMS.md`
and `audit/` artifacts. No human review is implied.

**[Proved; independently agent-checked rational certificate]** For the original corrected
mobile model's balanced replacement `(10,10) -> (9,11)`, the unfavorable
part of the exact static second coefficient is at most `0.0107 T_N`.
Keeping the actual quantum-clock gaps, both the energy and one-sided
curvature of the specified second-cumulant expression obey a corresponding
`0.011 T_N` bound for every `J>0`. The unchanged period-10 background
contributes a favorable term and is retained exactly. These results require
no bound on a nonzero period-10 harmonic. They do not bound higher connected
cumulants at physical coupling or prove thermodynamic sector selection.

## 1. Exact scope and source conventions

The Hamiltonian is the **original** Hermitian, one-site translation-invariant,
nearest-neighbour ten-state model, restricted to its legal all-vacuum-head
block at zero port and zero field. No modified nine-state clock or readout
is used. Fix `N=V`, `t>0`, and

```
nu = 2 cos(pi/11) + 10[cos(pi/10)-cos(pi/12)].
```

The target has `N/10` cells of length 10, with `N` divisible by 10 and
`N>=20`. Replace two consecutive target cells by lengths 9 and 11 while
leaving every exterior cell unchanged. All statements compare these two
specified legal words. They do not select among all words or illegal
sectors. Spectator bits at zero field and port give identical vacuum blocks.

In ordered material coordinates the exact operator is

```
H_w = H_ch + J sum_(c,s) A_(a_c+s) h_(b_c,s),
H_ch = -t sum_j (S_(j-1) S_j^* + h.c.),  sum_j g_j = V,
A_j = |g_j=0><g_j=0|.
```

For a cell of length `b`, the contacts are indexed `s=-1,...,b-1`:

```
h_-1  = (nu/2)|0><0|,
h_r   = (nu/2)(|r><r|+|r+1><r+1|)
                   - |r><r+1| - |r+1><r|,  0<=r<b-1,
h_b-1 = (nu/2)|b-1><b-1|.
```

Both endpoint halves are contact weighted. In particular, the material
head energy is not replaced by an unweighted `nu` per head. Their sum is
the original open-path clock `H_b=nu I-adjacency(path_b)`. Its normalized
ground vector and energy are

```
v_b(r) = sqrt(2/(b+1)) sin((r+1)pi/(b+1)),
epsilon_b = nu-2 cos(pi/(b+1)).
```

Put `a_(b,s)=<v_b,h_s v_b>`, `xi_(b,s)=(h_s-a_(b,s))v_b`, and

```
F_b(q) = ||sum_s exp(iqs) xi_(b,s)||^2,
Delta = epsilon_9+epsilon_11-2 epsilon_10
      = 0.00400720928955... > 0.
```

The source array of a word begins at its left exterior contact, so array
index zero represents physical material contact `-1`. Each cell contributes
all `b+1` contacts. Let `d_j`, `j=0,...,20`, be the unwrapped difference
between the `(9,11)` and `(10,10)` arrays. Its two exterior contacts stay
distinct in forming the source polynomial. On a finite ring they are
embedded by summing indices modulo `N`; consequently the same Fourier
formula is also valid at `N=20`, where the two contacts coincide.

The target period `p_0,...,p_9` has the first ten entries of `a_10`, with
the last endpoint added to `p_0`. Use one common origin for `p` and `d`:

```
dhat(q) = sum_(j=0)^20 d_j exp(-iqj),
phat_r = (1/10) sum_(j=0)^9 p_j exp(-2pi i rj/10),
q_r = 2pi r/10.
```

For the exact free bath ground state `Omega`, let

```
alpha_N = 1/2 - 1/[2N^2 sin^2(pi/(2N))],
x_j = (A_j-alpha_N)Omega,
G_ij = <x_i,(H_ch-E_ch)^(-1)_perp x_j>,
gamma_N(q) = sum_j exp(iqj)G_j0,
T_N = G_00 = (1/N)sum_q gamma_N(q).
```

There is **no factor of two** in this susceptibility convention. `G` is
positive semidefinite and circulant, hence `gamma_N(q)>=0`. All definitions
are finite-volume; no uniform bath gap is assumed.

## 2. Signed static kernel and the background cross term

Define the ten real coefficients and the continuous trigonometric kernel

```
c_r = -2 Re[dhat(q_r) conjugate(phat_r)],
C_N = sum_(r=0)^9 c_r gamma_N(q_r),
K_0(q) = 2F_10(q)-F_9(q)-F_11(q)-|dhat(q)|^2.
```

The exact balanced-defect coefficient in
`E_B-E_A=J alpha_N Delta+J^2 D_2+O_N(J^3)` is

```
D_2 = C_N + (1/N)sum_q gamma_N(q) K_0(q).             (1)
```

Indeed, the scalar term is
`-2d^T G sigma_A-d^T Gd`; the first term gives `C_N` because the target
profile is period 10. The clock term is
`2R_10-R_9-R_11`, with `R_b=(1/N)sum_q gamma_N(q)F_b(q)`.
Every unchanged clock cancels exactly. This proves (1) without charging
an extensive exterior energy to the defect.

The certificate proves, for **every** real `q`,

```
-0.0107 <= K_0(q) <= -0.00001,     c_r > 0 for all r.   (2)
```

The actual polynomial hull obtained in the proof is approximately
`[-0.0106872556815191,-0.0000160577262902224]`; rounded numbers are not
the verification step. Positivity of the exact bath weights gives

```
C_N - 0.0107 T_N <= D_2 <= C_N - 0.00001 T_N,
D_2 >= -0.0107 T_N.                                  (3)
```

For reference, the positive `c_r` are approximately

| r | c_r |
| ---: | ---: |
| 0 | 0.0001191688742735 |
| 1,9 | 0.0004816000759324 |
| 2,8 | 0.0000863601261590 |
| 3,7 | 0.0000791815499061 |
| 4,6 | 0.0000868058439352 |
| 5 | 0.0000904897027554 |

In particular `c_0=-2(epsilon_10/10)Delta>0`, retaining the known canonical
zero-mode cross term. The `q=0` value is not identified with the `q->0`
density-relaxation limit. The theorem uses the exact finite-volume response
on each channel; it makes no hydrodynamic replacement.

The former sufficient absolute estimate had balanced coefficients
`0.2989336339 P_N+9.5740430650 T_N`. For the one-sided balanced comparison,
(3) lowers the local-response coefficient by more than a factor 890 and
removes the need for upper bounds on `P_N`: those harmonics have a favorable
sign. This improvement uses the actual combined scalar and clock sources,
not a new bath bound. The net sign of `D_2` still depends on the bath.

## 3. Retain every finite-J clock denominator

Define the same auxiliary interpolation as in the previous contribution:

```
H_w(J,eta) = H_ch + J alpha_N H_mat,w
                         + eta J sum_j(A_j-alpha_N)h_j.
```

Its physical value is `eta=1`. At `eta=0` the ground state is the product
of `Omega` and the original sine clocks. Let `Delta E_res(J)` denote the
difference of the first-order energies plus the **exact second coefficient
in eta**, evaluated at `eta=1`. This definition does not assert that the
eta expansion converges to the microscopic energy at eta=1.

For each excited clock eigenmode `r`, let

```
delta_(b,r) = epsilon_(b,r)-epsilon_b > 0,
W_(b,r)(q) = |sum_s exp(iqs)<r|h_(b,s)|v_b>|^2 >= 0.
```

Each `W` is an even nonnegative trigonometric polynomial and
`sum_r W_(b,r)=F_b`. For `p=1,3` set

```
F_b^[p](q,x) = sum_(r>0) W_(b,r)(q)/(1+x delta_(b,r))^p,
K_p(q,x) = 2F_10^[p](q,x)-F_9^[p](q,x)-F_11^[p](q,x)
                                                   - |dhat(q)|^2.
```

The rational certificate proves a second, genuinely dynamical result:

```
K_p(q,x) >= -0.011,  for all real q, x>=0, p=1,3.       (4)
```

It is not inferred from the static cancellation (2). The clock gaps vary
with `b` and `r`, and the proof retains those distinct denominators.

To see its precise consequence, resolve the bath in a translation
eigenbasis. For a bath excitation `beta` of momentum `q_beta` and energy
`omega_beta>0`, put

```
w_beta = N |<beta|A_0|Omega>|^2/omega_beta >= 0,
x_beta = J alpha_N/omega_beta.
```

The response satisfies
`gamma_N(q)=sum_(beta:q_beta=q)w_beta`. Thus

```
Delta E_res(J) = J alpha_N Delta
  + J^2 [C_N+(1/N)sum_beta w_beta K_1(q_beta,x_beta)],  (5)

(1/2) Delta E_res''(J)
  = C_N+(1/N)sum_beta w_beta K_3(q_beta,x_beta).         (6)
```

Equation (6) follows from
`(d^2/dJ^2)[J^2/(omega+J alpha delta)]
=2 omega^2/(omega+J alpha delta)^3`.
The scalar cross term and scalar self term have no clock denominator;
both remain in (5)-(6). Combining them with (4) proves, at every such
finite volume and **every J>0**,

```
Delta E_res(J) >= J alpha_N Delta + J^2 C_N
                                          - 0.011 J^2 T_N,
Delta E_res''(J) >= 2 C_N - 0.022 T_N.                 (7)
```

The bound depends on the local susceptibility alone. The canonical
background term `C_N` is nonnegative and may be retained for a sharper
comparison, or dropped for a lower bound. Unchanged exterior clocks
are still subtracted exactly. No finite-J inverse gap uniform in `N`
has been inserted.

## 4. What the certificate actually verifies

Run, using only the Python standard library,

```sh
python3 contrib/unbounded_d10_numerics_20261128/theory/source_certificate.py \
  --output contrib/unbounded_d10_numerics_20261128/theory/source_certificate.json
```

The measured author run took 4.9 seconds. It performs source algebra only;
there is no many-body diagonalization or cluster task. The saved JSON has
integer interval endpoints and the small proof summaries. The script,
not displayed decimal approximations, is the reproducible certificate.

All interval endpoints are integers divided by `10^70`, rounded outward
after multiplication and division. A Machin alternating-arctangent
enclosure bounds pi. A reduced-angle cosine Taylor sum with an explicit
next-term remainder bounds every trigonometric constant. Products of
sine eigenvectors are rewritten as differences of cosines, eliminating
square roots from both static and spectral source coefficients.

For each trigonometric polynomial, replace `cos(kq)` by the Chebyshev
polynomial `T_k(x)`, then transform to Bernstein coefficients on
`x=2u-1`, `u in [0,1]`. The range is contained in the convex hull of
those coefficients. Exact dyadic de Casteljau subdivision improves that
hull. Static (2) needs five intervals and at most three subdivisions.
The same process proves

```
|dhat(q)|^2 <= 0.01024,
F_9(q) <= 0.306, F_10(q) <= 0.260, F_11(q) <= 0.224.    (8)
```

For (4), consider an `x` interval `[a,b]`. The positive removed-clock
weights are bounded below by using `x=b`; the negative inserted-clock
weights are bounded below by using `x=a`. This is valid because every
`W_(b,r)(q)>=0` and every clock gap is positive. The resulting lower
function is again a trigonometric polynomial, certified by Bernstein
subdivision. Failed boxes are split, never accepted by sampling. All
accepted boxes cover `[0,10000]`: 382 for `p=1` and 399 for `p=3`, with
1858 and 1942 total momentum intervals, respectively.

For `x>=10000`, drop the nonnegative removed-clock contribution and use
(8) with each inserted clock's smallest positive gap:

```
K_p(q,x) >= -0.01024
  - 0.306/(1+10000 delta_(9,1))^p
  - 0.224/(1+10000 delta_(11,1))^p.
```

The certified lower tail bounds are greater than `-0.010460` for `p=1`
and `-0.010241` for `p=3`, both above `-0.011`. This closes the unbounded
`x` interval. The coefficientwise sum of the independently constructed
spectral weights is also checked against the closed formula for `F_b`.

## 5. The remaining physical statement is narrower and explicit

There is still no proved uniform `sup_N t T_N` in this work. Numerical
values at `N=10,12` test the local response and the full momentum grid at
those sizes; they are not such a supremum. In particular `N=12` has no
period-10 harmonics or literal `(10,10)->(9,11)` patch. Its data cannot be
interpolated into an exact target-sector comparison. The sign certificate
is useful precisely because a lower bound for (7) no longer needs those
nonzero-harmonic upper bounds.

If one separately proved `t T_N<=tau` uniformly on compatible volumes,
(7) would give the second-cumulant allowance

```
Delta E_res(J) >= J alpha_20 Delta - (0.011 tau/t) J^2.
```

Here `alpha_N>=alpha_20` for these volumes. To turn this into a microscopic
selector allowance, one must additionally control the same-background
relative remainder
`Delta E_exact-Delta E_res`, including all connected eta-orders at least
three. For example a uniform lower curvature bound
`(Delta E_exact-Delta E_res)''>=-2r/t`, with no extra constant or linear
term at `J=0`, would yield the conditional bound

```
Delta E_exact(J) >= J alpha_20 Delta - [(0.011 tau+r)/t] J^2.
```

Neither `tau` nor `r` is supplied by the source certificate. No complete
thermodynamic selection, charged excitation gap, finite-port matching,
logical-band error budget, or unitary compact Virasoro central charge
follows. Only the balanced patch is covered by the new signed-kernel
certificate; head-number changes require their own checks.

No physical state, operator monomial, independent real coupling, or
coefficient-ratio improvement has been introduced. The result improves
control of the existing original model while retaining its known
coefficient hierarchy and infrared limitations.

Sources actually read: the campaign specification, the prior mobile
`PROOF.md` and `checks.py`, and the thermodynamic-selector
`SUSCEPTIBILITY.md`, `RETARDATION.md`, and `checks.py`. The derivation above
does not import a theorem from the modified all-n clock.
