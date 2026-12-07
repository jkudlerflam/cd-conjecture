# Fixed-coupling ground-sector selection for the eight-state wall bond

**[Proved and independently AI-checked.]** The physical ground sector is selected with the couplings fixed before the ring grows. For each fixed target, every sufficiently long compatible periodic ring has its full ground space in the translates of the prescribed wall pattern. The energy to enter any other wall-position sector has a strictly positive lower bound independent of ring length.

## Claim and hypotheses

Use the one-site translation-invariant Hermitian nearest-neighbour bond with six bulk levels $0,1,A,B,X_A,X_B$ and two wall levels $P,Q$. Use the four original $P\leftrightarrow Q$ flank transitions, the signed ordinary and express walks, the $P$-controlled switch, the conversion, the unit termination on $P X_A,P X_B$, and the wall chemical potential $\nu\lambda^2$. Fix $a=4$, $D\ge1$, $0<w\le1$. Both the field $\tau u$ on the data letter $1$ and the bond exchange $i\tau\chi(|10\rangle\langle01|-|01\rangle\langle10|)$ are allowed, for fixed real $u,\chi$ and $\tau=\lambda^2g^2$. The real selector uses $\chi=0$ and $u=-e$. Minimize over all additive charges. [Physical bond](../d8_wall_band_20261204/DERIVATION.md) · [Physical data controls](../d8_wall_band_20261204/chirality/README.md)

Fix $n\ge1$, $M=n+2$ bulk sites per target interval and $b=M+1$ physical sites per cell. Take either published scalar prescription at parameters satisfying its sufficient inequality. In each case use its own $B=B_M$, $\kappa=5B$ and $\nu=2F(M,M)-b\kappa$. In particular $D=8M$ suffices for the sharpened scalar prescription at every $0<w\le1$. Band-count conditions are additional restrictions when a particular leading band is wanted. [Original selector](../d8_wall_band_20261204/SELECTOR.md) · [Sharpened scalar bounds](../small_d_campaign_20261207/SCALAR_COST.md)

Take $g=t$, $\lambda=t^5$, $U=t^{-30}$. There is a $t_0>0$ depending on the fixed controls such that every $0<t\le t_0$ works for every $L\in b\mathbb N$ with

$$
 L\ \ge\ L_0=\max\left\{3b,\frac{16(16-\nu)_+}{\kappa}\right\}.
$$

For a competing pattern with $s\ge3$ walls let $A$ count adjacent wall-wall bonds and set

$$
 W=\sum_{m_i>M}(m_i-M)+\#\{i:m_i<M\}.
$$

If $E_*$ is the common exact energy of the $b$ selected translates, then

$$
 E_{\rm pattern}-E_* \ \ge\
 \begin{cases}
 2\lambda A+\tfrac12 B\lambda^2 W,& s\ge3,\\[2mm]
 2\lambda A+\tfrac18\kappa\lambda^2 L,& s=0,1,2 .
 \end{cases}
$$

The second line includes the wall-free ring. The gap can be very small at large $n$. The result concerns exact conserved wall positions. The interacting infrared theory and an unbounded microscopic Virasoro $c$ remain open.

## Why the error is local to a defect

1. Three layers of two-site rotations handle the large physical $Q$ energy on the whole Hilbert space. All Taylor remainders stay in the Hamiltonian. A cell can be arbitrarily long, but only a bounded number of remainder terms near its walls touch it. [Finite-depth construction](SEAMS.md)
2. In any exact ground state, the probability of a head or excited wall in a specified cell is $O(\lambda^2)$. Replacing one cell by its pinned all-zero state bounds the probability of an occupied flank by $O(\lambda)$. These estimates use the energy to excite that cell while treating its entire exterior exactly.
3. Vary the pair-emission term at one junction. The expectation of a local commutator determines the ground-energy change through $-2\lambda^2F(m,l)$. Distinct junctions flip different pairs of cell parities for $s\ge3$. The explicit error $\eta=o(\lambda^2)$ for opening a seam includes a finite collar and holds for the full physical energy. The first conversion correction has a definite sign and an interval-length-independent norm. [Seam estimate and constants](SEAMS.md) · [Boundary coefficient](BOUNDARY.md)
4. Cut around the wrong cells. Reuse the exact bottoms of the same open good runs in a selected ring and fill the remaining *total* length with target cells. The scalar cost grows with the length of a long wrong interval, paying for both weak data controls there. No excitation energy of a good run enters this comparison. [Gluing proof](GLUING.md)

A sufficient small-coupling test is $t\le1/2$, $v<1/2$ and

$$
 5\eta/\lambda^2 + b[(-u)_++|\chi|]g^2\le B/2,
$$

with $v,\eta$ specified in the seam proof. The left side tends to zero. Cutting every target seam gives $E_*\le-\kappa\lambda^2 L/2$ under this test. Completing the microscopic $Q$ square bounds each $s\le2$ competitor below by $2\lambda A-(16-\nu)_+s\lambda^2-[(-u)_++|\chi|]\tau L$. These two inequalities give the stated few-wall margin. The independent audit also gives a uniform target trial using products of finite open patches. [Few-wall proof and review](AUDIT.md)

## Reproduction and provenance

The coordinator developed the single-seam identity and the length-weighted comparison. Three fresh GPT-6.2 Astra workers used Max reasoning, including a dedicated independent auditor. The boundary and microscopic researchers and the auditor reviewed the local estimates. The computations test the mechanism on small systems. The proof supplies the ring-size-uniform bound. No Typhon jobs were submitted. [Launch and review record](PROVENANCE.md)

From this directory, the following checks require NumPy and run in seconds on the development machine.

~~~sh
python3 boundary_check.py
python3 audit_check.py
~~~

The boundary check uses unequal one-head trees and literal physical-word matrices. The audit checks the microscopic four-site bond with both real and chiral data controls, across all charge blocks of the six listed wall patterns. [Boundary output](boundary_checks.json) · [Audit output](audit_checks.json)
