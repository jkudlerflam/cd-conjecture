# Simultaneous endpoint degeneracies on 31 carrier masses

**[Proved at the listed masses.]** Set both physical fields and both
real swap components to zero. At each of 31 carrier masses from
1.90211304 to 8, all choices of imaginary swaps that close both
endpoint gaps have exactly four unit roots counting multiplicity.
They consist of the two double determinant zeros at k=±π/2. Each
of these inputs has a neighbourhood in the full physical control
space with at most four unit roots. The result concerns this method
of starting two crossings simultaneously, on these discrete masses.
[Complete Arb certificates and directions](certified_masses.json)

Write the upper off-diagonal imaginary swap as iS, with S real
skew-symmetric and S=uL+vR. For z=iw the symbol is i times
A(w)=S+wT−Tᵀ/w. The identity A(1/w)=−A(w)ᵀ and the even
matrix dimension imply that D=det A is a degree-at-most-eight
polynomial in y=(w+1/w)/2=sin k. At w=±1 the matrices are real
skew. Denote K=T−Tᵀ. The five homogeneous parts pⱼ of
Pf(K+S) have degrees 0,…,4 in u,v. Solving the two endpoint
equations then requires p₀+p₂+p₄=0 and p₁+p₃=0.

Put t=v/u. With the forms evaluated at (1,t), eliminating the
radius by u²=−p₁/p₃ gives the projective sextic

    p₀ p₃² − p₁ p₂ p₃ + p₁² p₄ = 0.

For every listed mass the code excludes zero swaps and the
vertical direction, isolates six simple real roots of this sextic,
checks p₃≠0 and verifies that u²>0 at each. There are twelve signed
solutions. Simultaneous sign reversal sends y to −y and gives the
same quotient-coefficient dominance. At each solution the exact
factorization is D(y)=(y²−1)Q(y) with deg Q≤6. Seven physical
determinants enclose the power coefficients of Q, and an eighth
checks the interpolation. At every projective direction
|Q₀|/Σⱼ₌₁⁶|Qⱼ|>10.30943. Thus Q has no zeros on [−1,1] and
D(sin k) has exactly the two stated double zeros. The remaining
twelve roots stay away from the circle under sufficiently small
perturbations, by continuity and det T≠0.

The manager verified every direction at 1536 working bits and 440
root bits. The independent auditor checked the reduction and the
multiplicity argument. Slurm 17873155 supplied the original 31-mass
exploration with 100-decimal arithmetic. Its raw records include
two extra sign-reversed representatives at masses 5 and 8. The
exhaustive projective certificate yields six directions at every
mass. The exploratory script now identifies sign reversals.
[Original job archive](../data/d7a07-skew-2132/verified.json) · [Arb checker](certify_endpoints.py)

```sh
python certify_endpoints.py --output /tmp/eight-bit-endpoints.json
```
