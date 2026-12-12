# (T2) Conditional \(c_{\rm eff}=n\) at physical \(d=9\)

[proved] The excited clocks and charged heads can be summed out exactly for the finite torus partition function. At each fixed \(n\) the resulting problem has \(n\) complex lattice fermions per cell, a fixed free transfer \(e^{-\tau h}\), and a perturbation arbitrarily small in an exponential space and imaginary time norm. It includes the coupling out of the code to all orders. The interaction can connect different times. I have no exact instantaneous data-only Hamiltonian or convergent infinite order Schrieffer-Wolff transformation.

[conditional on P] For every \(n\) there are fixed couplings for the modified nine-state nearest-neighbor bond such that the low spectrum on \(L=(n+1)M\) has the Gaussian oscillator count \(c_L=c_R=n\) and compact zero modes with size-dependent offsets. One obtains \(n>8\) in this spectral sense by taking \(n\ge9\). A microscopic unitary Virasoro limit remains unproved.

[proved] There is a problem with T1 as written. Even a free ring with nonresonant Fermi points generally has a filling correction of order \(1/L\). The two parity sectors of the spin chain do not remove it. For the free example \(h(k)=1-2\cos k\), \(M(E_M-M e_f)/(2\pi v)\) tends to \(-1/12\) on \(M=6l\) and \(-1/18\) on \(M=6l+1\), with \(v=\sqrt{3}\). See [PROOF.md, section 10](PROOF.md#10-free-normalization-and-the-obstruction-on-rings-proved).

[conditional on P] Write \(b=n+1\), \(W=\lambda^2g^2\zeta D^{-2b}\) with \(\zeta\) the squared product of the two vacuum clock endpoint amplitudes, \(J={\rm diag}(s_a)\) with \(s_a\) the crossing signs, and \(\chi_a=s_a k_a^*/(2\pi)\) for the dressed Fermi angles. Let \(u_j\) be the absolute eigenvalues of \(V_G^{1/2}J V_G^{1/2}\) for the positive dressed current matrix \(V_G\), and \(U_j=bW u_j\) the speeds in physical sites. The corrected formula is
\[
 E_L=e_0 L-\frac{\pi}{12L}\sum_{j=1}^{2n}U_j+
 \frac{\pi bW}{L}\min_{z\in\Lambda}(z-M\chi)^t V_G(z-M\chi)+o(L^{-1}).
\]
Here
\[
 \Lambda=\{z\in\mathbb Z^{2n}:\textstyle\sum z_a\text{ even}\}
 \ \cup\ \{z\in(\mathbb Z+1/2)^{2n}:\textstyle\sum z_a\text{ odd}\}.
\]
For the entire low spectrum take all \(z\) instead of the minimum and add \((2\pi/L)\sum_{j,l\ge1}l U_j m_{jl}\), with \(1\le j\le 2n\) and nonnegative oscillator occupations. Each fixed ordered level has error \(o(L^{-1})\). Take \(b\) identical copies for the translated vacua. No claim is made for incompatible lengths.

[conditional on P] The T1 vacuum coefficient is recovered on a subsequence \(M\chi\to0\bmod\Lambda\), or after subtracting the displayed zero-mode cost. Pairing right and left speeds uses their arithmetic means in the \(-\pi/(6L)\) convention. Along the successor sizes the offset tends to \(\chi\notin\Lambda\). There cannot be one constant \(1/L\) coefficient on all compatible rings in this weak phase. The oscillator spectrum identifies the speeds separately. A single Casimir coefficient without that information fixes only a weighted sum. Multiple velocities and the lack of a microscopic stress-tensor limit matter for the original CFT conjecture.

## The single input P [assumed]

Here is the full hypothesis, using the contraction conventions of [PROOF.md, sections 7 to 9](PROOF.md). Consider a one-dimensional \(n\)-orbital Hermitian nearest-neighbor symbol \(h(k)\) with \(h(0)<0,\ h(\pi)>0\), \(n\) simple positive and \(n\) simple negative roots of its determinant in \((-\pi,\pi)\), with signed slopes of sign \(s_a={\rm sign}(k_a)\). The absolute eigenvalue slopes \(v_a^0\) need not be distinct. Require all angles distinct and all different unordered pair sums, including repetitions, distinct modulo \(2\pi\).

For every such \(h\), for every sufficiently small fixed \(\tau>0\), there is an \(\varepsilon(h,\tau)>0\) for the following statement. Put \(n\) Grassmann pairs on each vertical link of an \(M\times N\) torus. Gate \((x,r)\) uses \(\bar\psi_{x,r}\) and \(\psi_{x,r-1}\). The contraction \({\cal L}\) is the pair product with \({\cal L}(1)={\cal L}(\psi\bar\psi)=1\) and zero on single generators, respecting anticommutation. Use spatial sign \(\sigma\), temporal sign \(\theta\), and the free one-particle matrix \(h_\sigma\) with this spatial boundary. Form
\[
 Z_{\sigma,\theta}={\cal L}\exp\left[
 \sum_r \bar\psi_r e^{-\tau h_\sigma}\psi_{r-1}
 +{\cal P}_{\sigma,\theta} K + R^{\sigma,\theta}_{M,N}\right],\qquad
 Z=\tfrac12\sum_{p=\pm1}(Z_{-p,-1}+p Z_{-p,+1}).
\]
\(K\) is a translation-invariant plane interaction on connected gate sets, neutral in the data fields, even, invariant under antilinear order reversal exchanging \(\bar\psi_{x,r}\) with \(\psi_{x,-r-1}\). Require
\[
 \|K\|_1=\sup_z\sum_{A\ni z}e^{|A|}
   \sum_{\text{monomials }m}|K_A(m)|<\varepsilon(h,\tau).
\]
Include scalars and keep support labels. With \(d_*=\min(M,N)\), periodize the terms of size \(<d_*/4\) with both signs. Allow neutral corrections with \(\|R^{\sigma,\theta}_{M,N}\|_1\le C e^{-d_*}\) for a finite size-independent \(C\). For each large \(M\) require \(Z(M,N)\) for all large \(N\) to be the sum of the \(N\)-th powers of a finite list of positive numbers independent of \(N\), allowing multiplicities.

P asserts that there exist a bulk energy \(e_f\), real \(k_a^*\) and a real positive symmetric \(V_G\), independent of size, with \(k_a^*\to k_a,\ V_G\to{\rm diag}(v_a^0)\) as \(\|K\|_1\to0\), taking those values at zero. With \(u_j,\chi,\Lambda\) as above, uniformly for \(t=N\tau/M\) in compact subintervals of \((0,\infty)\),
\[
 e^{N\tau M e_f} Z =
 \frac{\exp[(2\pi t/24)\sum_{j=1}^{2n}u_j]}
 {\prod_{j=1}^{2n}\prod_{l\ge1}(1-e^{-2\pi t l u_j})}
 \sum_{z\in\Lambda} e^{-\pi t(z-M\chi)^t V_G(z-M\chi)}+o(1).
\]
This is a fixed-aspect torus statement for weak lattice fermions. It involves no clocks, charge carriers, or microscopic spin matching premise.

## What is proved before P

[proved] Sections 1 to 4 of [PROOF.md](PROOF.md) give the sector gap, full bit-space signs, all-\(n\) free symbol, and a local rotation through second order. After fixing the band I use \(\lambda=g^4>0\), with the supplied readout \(h_L=W\epsilon/q^2\). Sufficiently small \(g\) enforces the exact selector as well. The choice is made once for each \(n\).

[proved] For the exact transfer over microscopic time \(\tau/W\), each connected set of excited propagators reaching a time boundary has an integrable time coordinate. Otherwise its earliest insertion must create excitations from the local vacuum and costs \(O(\lambda^3)\). Its one free time integral costs at most \(\tau/W\). The ratio \(\lambda^3/W=g^2/s_0\) tends to zero at fixed band parameters, \(s_0=\zeta D^{-2b}\). Two tree estimates sum the histories. Their finite torus trace admits a local fermionic contraction by assigning parity bits on excited links, contracting them inside each neutral component and taking the connected logarithm. Sections 5 to 8 prove (15), with \(\|K\|_1=O(g^2)\) at fixed \(\tau,n\). This retains arbitrary excited histories and all winding terms. The positivity condition of P is the exact trace in one translate. Sections 9 to 11 check P at the free reference and deduce the interacting levels from P by convergence of positive heat traces.

[proved] Write \(\delta_2,\delta_4\) for the minimum circular separations of distinct roots and of distinct unordered pair sums, respectively. A uniform angular displacement below \(\min(\delta_2,\delta_4)/16\) preserves both nonresonance conditions for the dressed angles. This concerns neutral processes with two and four external legs at every perturbative order. The bare margins give no self-energy bound.

[heuristic] The independent numerical check at the supplied \(n=2\) point gives \(\delta_2\simeq0.0053241660,\ \delta_4\simeq2.9770755\,10^{-7}\) in cell units. Only the pair margin is of order \(10^{-7}\). These are numerical diagnostics without interval certification.

[proved] The readout contributes \(-2h_L^2 C_{ij}n_i n_j\) for \(i<j\) with \(C_{ij}>0\). Its sign does not fix the full forward matrix. At a sufficiently nearby Gaussian point every neutral integer transfer with squared norm at least six has dimension above two, including higher commensurabilities. Section 12 gives the bound. Reaching such a point is the infrared question.

[heuristic] I do not know a constructive RG theorem giving P. Section 13 compares the spin-chain and Hubbard results of Benfatto, Falco and Mastropietro, edge transport work of Mastropietro, Porta and collaborators, and the Ising finite-size result of Giuliani and Mastropietro. The offline references and their scopes are marked [citation to verify]. The unresolved issue is a multichannel theorem for the weak, time-dependent lattice kernels with fixed microscopic parameters, moving Fermi edges, marginal forward scattering and the absolute torus normalization. A proof only for instantaneous interactions would leave a further step.

## Reproduction

[proved] Both scripts ran locally. They are checks of specific formulas and signs. The all-\(n\) argument and the uniform estimates are analytic.

* Run `python3 -B check_rings.py` for the supplied two-channel carrier at 70 and 95 decimal digits, the one-band offsets and two-band free energies and torus traces. It uses numpy and mpmath.
* Run `python3 -B check_seams.py` for exact exterior-algebra signs on three finite tilings, including odd logical vertices, temporal winding and a spatial seam. It uses the Python standard library.
