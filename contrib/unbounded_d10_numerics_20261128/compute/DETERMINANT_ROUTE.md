# A finite determinant route and its numerical limitation

2026-11-28. **[Derived finite algebra; tiny numerical checks; no large-N
susceptibility result.]** This is a possible way to reach period-ten
compatible N20 without building its exponentially large gap matrix.
It uses the exact Bethe formula of the original mobile bath, not a
same-grid particle-hole truncation. The naive float64 implementation
already fails at long imaginary time on tiny rings; it must not be
used as an unchecked replacement for the validated gap-space solver.

Let N=V be even and L=2N. For material momentum q=2pi ell/N, define

```
I_k = k−(L−1)/2,             k=0,...,L−1,
p_k(q) = (2pi I_k+q)/L,
epsilon_k = −2 cos p_k,
M_ak(q) = sum_(y=1)^(L−2) exp[i(p_k(q)−p_a^0)y],
r_ell = ell+N(L−1)/2  modulo L.
```

The ground momenta p_a^0 are the N symmetric filled-sea momenta.
A Bethe subset K of N indices contributes in this sector precisely
when sum_(k in K) k = r_ell modulo L. Its contact matrix element is
det(M_K)/[N L^(N−1)]. Consequently the connected imaginary-time
Fourier contact kernel whose integral is gamma_N(q) is

```
C_ell(tau) = N sum_(K in sector ell, K != ground)
                  |det(M_K)/[N L^(N−1)]|² exp[−tau(E_K−E_0)].
```

It admits the following finite determinant identity. Put z_s=exp(2pi i s/L),
W=M/L, and

```
B_s(tau) = W diag(exp[−tau(epsilon_k−E_0/N)] z_s^k) W†.

C_ell(tau) = (L²/N)(1/L) sum_(s=0)^(L−1)
                     z_s^(−r_ell) det B_s(tau)
                    − 1_(ell=0) N alpha_N².
```

Proof: Cauchy–Binet expands det(M diag(w) M†) into
sum_K |det M_K|² prod_(k in K) w_k. The finite root filter selects
the residue of sum k. Distributing exp(tau E_0) equally across the
N chosen weights gives exp[−tau(E_K−E_0)]. Replacing M by W supplies
L^(2N), and the Bethe normalization leaves the factor L²/N. Finally
the only zero-energy term is the ell=0 ground state, of weight
N alpha_N², which is subtracted explicitly. This proves the identity
using the established complete finite Bethe basis.

At each q and tau this uses L determinants of size N. Its arithmetic
operation count is polynomial in N, but this observation does not
bound the numerical precision needed or justify interchanging limits.
The susceptibility would require integrating C from zero to infinity.
No integrator, controlled tail bound, or stable long-time algorithm is
claimed here.

`determinant_time.py` compares the formula with the complete Bethe sum
at every material momentum for N4 and N6, at tau=0,1/4,1,4,8,16. The
run is a tiny local algebra check, about 0.006 seconds, not a many-body
production calculation. All values through tau=4 agree to 3.03e−14 in
absolute error. At tau=16, the largest absolute error is 4.21e−5;
some true kernels are extremely small, making relative errors enormous.
The full rows and source hash are preserved in `determinant_time.json`.

The problem is not missing particle-hole states. Complex root filtering
must cancel unconstrained subset contributions, while weighted Gram
matrices become ill-conditioned and the q=0 connected kernel subtracts
a constant ground contribution. The auditor's separate 50/80-digit
implementation repairs selected tiny tau=16 cases. A validated large-N
scheme combining adequate precision, explicit low-state subtraction or
another stable representation with a controlled spectral tail remains
unimplemented. This
failure is specific to naive float64 evaluation at long imaginary time;
it neither refutes the exact identity nor proves a divergent response.
