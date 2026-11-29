# A separate check of the pair-product discriminant

November 29, 2026. **[Checked at five sizes]** For $2\le n\le6$ we independently verified the campaign's simple mass-2 witness $\kappa_L=1+i$ with the other weak coefficients zero, and its witness $\kappa_L=1,\ \kappa_R=i$. All $n(2n+1)$ unordered products of the $2n$ complex Bloch roots are distinct. The campaign's separate calculation covers $2\le n\le20$. The number of unit-circle roots for these particular swap-only backgrounds does not follow from the product test. [Campaign result](../d7_campaign_20261129/NONRESONANCE.md)

Take $p=2521$ and primitive multiplicative generator 17. Since $4$ and $n+2$ both divide $p-1$ for every stated size, this determines a reduction of the cyclotomic ring by sending $\zeta_{\mathrm{lcm}(4,n+2)}$ to the corresponding power of 17. We reduce the exact rational transfer from the [companion construction](COMPANION.md). The reduced determinants are nonzero. With $\zeta=\zeta_{n+2}$, the physical clock weights reduce from $(2-\zeta^{j+1}-\zeta^{-(j+1)})/[2(n+2)]$. We use the reductions of the actual conjugate entries of the Hermitian swap on the subdiagonal.

The $2n$ roots $z_i$ of the monic Bloch determinant are the eigenvalues of

$$
A=\begin{pmatrix}0&I\\-T^{-1}T^t&-T^{-1}M\end{pmatrix}.
$$

Indeed a block determinant gives $\det(zI-A)=\det(Tz^2+Mz+T^t)/\det T$. Form $m=n(2n+1)$ and the traces $s_j=\mathrm{tr}(A^j)$. The power sums of the unordered products are $b_j=(s_j^2+s_{2j})/2$ by expanding the square. The $m$ by $m$ Hankel matrix $H_{ij}=b_{i+j}$ for $0\le i,j<m$ factors as the product of the Vandermonde matrix on $z_i z_j$, $i\le j$, with its transpose. Its determinant is the squared Vandermonde product. This method uses direct traces and a single modular determinant. It bypasses interpolation of a determinant polynomial and reconstruction of the pair-product polynomial.

| $n$ | Number of products | $\det H$ for $\kappa_L=1+i$ | $\det H$ for $\kappa_L=1,\kappa_R=i$ |
| ---: | ---: | ---: | ---: |
| 2 | 10 | 1604 | 1604 |
| 3 | 21 | 1029 | 1359 |
| 4 | 36 | 351 | 1023 |
| 5 | 55 | 1703 | 1946 |
| 6 | 78 | 2056 | 1450 |

All values are residues modulo 2521. A nonzero residue certifies a nonzero algebraic discriminant in characteristic zero, since after inverting the finitely many checked nonzero denominators reduction is a ring homomorphism. A purely imaginary control used as a diagnostic gives zero for all five sizes. A zero residue alone does not decide the characteristic-zero discriminant.

For each fixed $n$ certified by either calculation, $T(a)$ is rational in $a$, the clock weights remain fixed, and the determinant at $a=2$ is nonzero. Hence the witness can fail at only finitely many admissible masses. At each other mass this gives a nonzero discriminant polynomial in the six physical background coefficients. Interpolating a simple-crossing point towards a witness keeps its transverse real crossings for a small parameter interval and encounters only finitely many discriminant zeros. A small mass change gives the corresponding statement on open mass/field regions. The all-$n$ two-pair cut theorem has its own physical chirality proof, independent of the finite modular range. [Code](modular_audit.py) · [Raw output](modular_audit.json)
