# The exact three-flavour restriction with the primary controls

2026-11-28. **[Proved finite projection constraint; no no-go theorem.]**
Author `/root/compression_rules`, `gpt-6-astra`, reasoning `max`.

The primary seven-state seed has weak parameters mu,eta and one complex
kappa multiplying the two matched LL/RR swaps. Keeping **exactly these
four real controls** at n=3 does not permit an arbitrary Hermitian
tridiagonal matrix.

Let

```
a=(5-sqrt(5))/20, b=(5+sqrt(5))/20,
v²=(a,b,b,a), p=(1-a,1/2,a), s=1-b.
```

The onsite matrix is exactly

```
M = [ A+B, C,   0
      C*,  A,   C
      0,   C*,  A-B ],
A=mu+eta/2, B=eta(1/2-a), C=s kappa.                  (1)
```

Thus it has both constraints
`M00+M22=2M11` and `M01=M12`, as well as `M02=0`. Its three eigenvalues
are `A, A±sqrt(B²+2|C|²)`. This spin-one matrix structure follows from
the actual clock profile, not from a freely chosen logical basis.

The leading hopping is independently fixed by the same scalar formula
as the two-flavour seed, now on path_4:

```
T = [ -29114923/28749600000, -9838709/9583200000, -5117509/9583200000
      -53812309/9583200000, -69800369/14374800000, -32305769/14374800000
      -205185509/9583200000,-187880969/14374800000,-69800369/14374800000 ].
```

`exact_seed7.scalar_hopping(3)` produces these fractions by exact inversion
of the 16 by 16 pair-clock matrix. There is no numerical fitting of T.

For real C, write `K=T+T^T`, `Z=T-T^T`, and choose the real vector z
whose cross-product matrix is Z. Then the exact reciprocal determinant is

```
det h(k)=det(M+K x)-(1-x²) z^T(M+K x)z, x=cos k.      (2)
```

This is a cubic in x. Its leading coefficient is `8 det T`; its
quadratic, linear and constant coefficients are, respectively, linear,
quadratic and cubic functions of A,B,C with lower-degree corrections.
Equation (2) reduces the fixed-control six-root question to an explicit
three-variable real algebra problem. Once a real point with three
distinct cosine roots in (-1,1) is found, an imaginary C must still be
shown to separate its resonances; that step is not automatic for n=3.

The bounded failed target-root solve reported by `candidate_checks`
does **not** prove that (1) lacks six-root points. No such no-go is
claimed. Conversely, a matrix outside (1) cannot be used as evidence for
this four-control family.

Two distinct ways to enlarge the controls must be counted separately:

| Physical change | Real weak controls | Consequence at n=3 |
|---|---:|---|
| Primary: matched complex kappa | 4 | Equation (1) |
| Independent complex kappa_L and kappa_R on the existing two swaps | 6 | Arbitrary complex nearest-neighbour entries; diagonal still arithmetic |
| Also add zeta `|W R1><W R1|` | 7 | Every Hermitian tridiagonal 3 by 3 matrix |

The middle row adds two independent couplings but **no operator support
or physical state**. The last row adds one diagonal monomial as well as
one coupling. The distinct three-flavour candidate of
[`../candidate_checks/`](../candidate_checks/) is being certified in the
middle row; it does not need the zeta readout. Its independent audit and
finite algebra status belong to that contribution. It is not a result
for the four-control primary family until a new transfer argument is
provided.

For every n, the six-control same-support family is still only

```
M_n=mu I+eta diag(p_i)
     + upperdiag(kappa_L B_L+kappa_R B_R) + h.c.,
```

with the diagonal counted once and profiles defined in README.md. For
n>=4 it does not span arbitrary tridiagonal matrices. No arbitrary-n
leading-band or CFT conclusion follows from successful n=2 and n=3
members. A useful next exact target is a special all-n root mechanism
within this six-real-parameter structured family.
