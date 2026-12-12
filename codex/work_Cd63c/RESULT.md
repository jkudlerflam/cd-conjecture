# Cd63c. The doubling constant for XYZ

[proved] For every real zero-field XYZ bond on a qubit ring and every \(L\ge2\),
\[
             L(E_{2L}-2E_L)_+\le550\pi M .
\]
The constant improves to \(500\pi\) if \(L\) is even or \(J_xJ_yJ_z\le0\). Here \(M\) is the sum of the two largest magnitudes of the three Pauli couplings. This includes the critical lines, all frustrated signs and both oriented bonds at \(L=2\). At \(M=0\) both sides vanish. No gap, infrared assumption or Bethe completeness assumption enters the estimate. See [PROOF.md](PROOF.md), Sections 1 to 11.

[proved] Write \(A\ge B\ge|C|\) for the ordered magnitudes with \(C\) carrying the product sign. For the bond \(-A XX-B YY+C ZZ\) in the strict chamber \(A>B>|C|\), the ring energy differs from one common bulk term \(L e\) by at most \(200\pi M/L\) on even rings and also on odd rings when \(C\le0\). Even rings reach this representative by staggering. At negative product, taking the absolute values of the two flip entries with a minus sign gives the necessary odd-ring comparison. At nonnegative product, reflection gives \(2E_L\ge E_{L-1}+E_{L+1}\) on odd rings. The latter comparison accounts for the larger constant.

[proved] The finite-size input is an ordered counting equation, (18) of the proof. The even ring uses \(L/2\) roots. The odd ring needed for negative product uses \(L\) roots on twice the imaginary period, with a \(Z\) twist in the transfer trace. The even branch follows from a product of local spinors. For the odd branch the inversion products agree to order \(L+1\) at two regular points. At the free point the half-period shift doubles this count and fixes the product. The ground-state zero locations then give local uniqueness. Continuation and the energy estimate are in Sections 7 to 10.

[proved] Whenever \(A>B>0\) the estimate is exponential at large sizes, uniformly in the smallest magnitude and all signs. Set
\[
 \tau=\frac{1}{2\sinh\!\left(\dfrac{\pi^2}{4\operatorname{arctanh}\sqrt{(A-B)/(A+B)}}\right)}.
\]
For \((L-1)\tau\ge512\),
\[
       Q_L^+\le\frac{6\pi L}{\exp(\pi(L-1)\tau/4)-1}.
\]
Section 14 also gives a rate in elliptic coordinates. At \(A>B=0\) the positive part vanishes. The signed difference can stay negative. On an odd antiferromagnetic Ising ring with coupling \(J>0\), the signed difference \(E_{2L}-2E_L\) equals \(-4J\).

## Extensions

[proved] For
\[
 h=J_xXX+J_yYY+J_zZZ+D(XY-YX)+\tfrac{b_z}{2}(ZI+IZ)
\]
at \(J_z=0\), the constant is \(\pi^2/4+2\pi\), reduced to \(\pi^2/4\) if \(D=0\). The doubled antiperiodic grid consists of two shifted copies of either short grid. Switching a pair near an even-odd energy crossing bounds the parity cost. This is a finite-ring statement, Section 12.

[proved] For the same bond with \(J_x\ne0\) and
\[
       |J_y|+|J_z|+|b_z|+2|D|\le |J_x|/(6\exp(1)),
\]
the constant is 12, with simultaneous field, DM and interaction allowed. Axis relabelings are allowed. A wall-spin transformation turns the dominant exchange into an on-site cost. The seam moves out of every expansion term supported on a lifted interval, Section 13.

[proved] For a general qubit bond in the nine-parameter gauge of the task, choose a basis with the uniform field diagonal with entries \(-B_h,B_h\), where \(B_h=|\boldsymbol b|>0\). If the maximum absolute column sum of the two-spin part in this product basis is at most \(B_h/(4\exp(1))\), the constant is \(9/2\). Section 13 proves this by a convergent expansion around the polarized vacuum.

[proved] A spin rotation with constant angle increment \(\phi\) changes the hopping by \(e^{i\phi}\) and the pair term by \(e^{i(2j+1)\phi}\). For \(D\ne0\) and \(J_x\ne J_y\), removing the hopping phase in this way leaves a site-dependent pair phase. Section 15 gives the limits of this rotation, the field-sector argument and norm perturbation theory.

## Scope

[assumed] If in a particular chain the finite-size limit in the question holds, \(Q_L\to\pi\sum_a c_av_a/(4M)\), the uniform XYZ estimate implies \(\sum_a c_av_a\le2000M\) by taking the even subsequence. The premise is unnecessary for the ring bounds. The constants here do not establish the sharp velocity conjecture.

The unrestricted interacting axial DM or field problem and the unrestricted qubit problem remain unresolved here. I did not obtain an unbounded family. The proof is a single-author derivation without independent review.

## Reproduction

Use Python 3 with NumPy and SciPy from this directory. The checks use floating-point diagonalization. The analytic bounds do not rely on numerical margins.

[numerical] `VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B check_xyz.py` checked 143 doublings, six seeded random triples and seven controls at every \(L=2,\ldots,12\) through \(2L=24\). The largest random value was 3.324677435 at \(L=2\). The antiferromagnetic Heisenberg control reached 4. The short sizes were also checked in the full spin space. The largest reduced block had dimension 89,010.

[numerical] `python3 -B check_roots.py` compared (20) to 168 spin ground energies through 12 sites. The largest absolute error divided by \(M\) was below \(2\times10^{-13}\).

[numerical] `python3 -B check_transfer.py` checked the local spinor identity and 63 actions of the full transfer matrix on the chosen ground vector. The largest residual divided by the larger of the action norm and \(|h_0(\gamma)|^L\) was below \(3\times10^{-14}\).

[numerical] `VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B check_extensions.py` checked 52 fermion energies or wall spectra, with largest absolute error below \(2\times10^{-14}\), and 55 doublings for the extensions.
