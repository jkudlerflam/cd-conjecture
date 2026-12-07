# How much one physical wall junction lowers the ground energy

**[Proved.]** On a ring with at least three walls one can cut any set of $d$ junctions into open runs at a ground-energy cost

$$
 2\lambda^2\sum_{j\ {\rm cut}}F(m_j,m_{j+1})\ \pm\ d\,\eta(t),
 \qquad \lim_{t\downarrow0}\eta(t)/\lambda^2=0.
$$

The open Hamiltonians, the treatment of the data terms and a sufficient explicit $\eta$ are given below. Every constant is independent of the length of the ring, the lengths of wrong intervals and the ground-state degeneracy. The exact exterior Hamiltonian is retained when estimating one cut. Only the energy of a local head or an excited wall enters a denominator.

## Cells and controls

Fix $a=4$, $D\ge1$, $0<w\le1$, $g=t$, $\lambda=t^5$, $U=t^{-30}$ and $0<t\le1/2$. Use the eight-state physical bond, unit express termination and wall chemical potential $\nu\lambda^2$. Write $\tau=\lambda^2g^2$. Allow the physical field $\tau u$ on the letter $1$ and the Hermitian exchange $i\tau\chi(|10\rangle\langle01|-|01\rangle\langle10|)$ on each bulk-bulk bond, with fixed real $u,\chi$. In the original field convention $u=-e$. The exchange preserves the head count in each interval. Its operator norm on one bond is $\tau|\chi|$. [Literal physical rules](../d8_wall_band_20261204/bond.py) · [Chiral exchange](../d8_wall_band_20261204/chirality/README.md)

A cell consists of its left wall and the $m_i\ge0$ following bulk sites. To apply the seam estimate delete both weak data controls in each wrong cell before starting. Restoring them costs at most $\tau d_-\sum_{\rm wrong}m_i$ in the lower bound, where $d_-=\max(0,-u)+|\chi|$. The data terms $f_i$ retained on good cells have norm at most $\phi=M(|u|+|\chi|)\tau$. No exchange directly spans a physical wall.

Let $p_i$ project onto the $P$ wall and head-free data in the entire cell. Let $h_i$ include the $UQ_i$ term ($Q_i$ is the excited-wall projector), head energies, all walks, the conversion with amplitude $g$, and the switch and termination conditioned on its left wall being $P$. All act within this cell. In every physical word, one can charge absolute off-diagonal row weight at most $2+1+|g|$ to each head. The termination is nonnegative. Head count and wall state are conserved by $h_i$. Consequently

$$
 h_i p_i=0,\qquad h_i\ge \Delta(1-p_i),\qquad \Delta=1/2.
$$

This estimate includes arbitrarily many heads in a long interval.

## An exact finite-depth change of basis for the $Q$ ports

For wall $j$ write $A_j=|Q\rangle\langle P|_j C_j$, where $C_j=L_{\rm left}+R_{\rm right}$ uses the two partial isometries in the [bond derivation](../d8_wall_band_20261204/DERIVATION.md). Omit missing flanks. Put $A=\sum_j A_j$, $N=\sum_j Q_j$, $S=A-A^\dagger$ and $T=A+A^\dagger$. The physical high-energy part is $U(N+\alpha T)$ with $\alpha=\sqrt{\lambda/U}=t^{35/2}$. Split $S=S_L+S_R$ by flank. The bonds within either flank layer are disjoint, even when one bulk site is shared by two walls. Conjugate the whole Hamiltonian by

$$
 \mathcal U(x)=\exp(xS_L/2)\exp(xS_R)\exp(xS_L/2),\qquad x=\alpha.
$$

Multiplication through $x^2$ gives the same two Taylor coefficients as $\exp(xS)$. Since $[S,N]=-T$ and $[S,T]=2[A,A^\dagger]$, the retained high-energy terms are $UN+\lambda[A,A^\dagger]$. This manipulation is on the full Hilbert space of the wall pattern. In particular no global resolvent involving $UN$ is needed.

The diagonal-in-wall-index contribution to the commutator is

$$
 -C_j^\dagger C_j+Q_j(C_j C_j^\dagger+C_j^\dagger C_j).
$$

From the first term, each actual flank contributes $-L^\dagger L$ or $-R^\dagger R$ and each two-sided junction contributes

$$
 V_j=-(L^\dagger R+LR^\dagger),\qquad \|V_j\|\le2 .
$$

Index $V_j$ by the edge between cells $j,j+1$ (the physical wall of cell $j+1$). It acts on the two flank bulk sites and flips head parity in both cells. Put $V_j=0$ for a missing flank. Add the physical $2\lambda$ per wall. The remaining diagonal is a constant $2\lambda N_0$ plus $\lambda\sum_i b_i$, where $N_0$ is the number of empty intervals. The positive $b_i$ is the sum of $I-L^\dagger L$ on its last site and $I-R^\dagger R$ on its first site when $m_i>0$. Thus $\|b_i\|\le2$ and on head-free words it counts occupied flanks with multiplicity.

Denote the remaining order-$\lambda$ operators by $Q_X$. They annihilate the local all-$P$ wall subspace on both sides. They consist of the displayed same-wall $Q_j$ term of norm at most 8 and exchanges between two walls sharing one bulk site. An exchange plus its adjoint has norm at most 4, since only the shared partial isometries enter their commutator. Distinct wall flips on disjoint bulk sites commute in $[A,A^\dagger]$. Each $Q_X$ is supported on at most two cells. Their norm sum touching any one cell is at most 32, allowing for both neighbours.

Retain all Taylor remainders $R_X$ exactly. They obey

$$
 r_0=10^6(J+1)\alpha,\qquad J=D+20+|u|+|\chi|,\qquad
 \sup_i\sum_{X\ni i}\|R_X\|\le r_0.                       \tag{1}
$$

Here the supports include the entire physical circuit footprint, including any tensor identities inside it. To verify (1), split the unchanged physical terms other than $UN$ and the wall flips into one on-site term and one two-site term per physical site, each of norm at most $J$. Wall chemical potentials and the $2\lambda$ scalar commute with the circuit. Conjugating a root of at most two sites involves at most $2+4+6=12$ unitary gates and extends its interval by at most three sites at either end. Its $k$th derivative in real $x$ has norm at most $24^k$ times its original norm, by the product rule and the isometry of unitary conjugation. A mass root after second order has remainder at most $U(24\alpha)^3/6=2304\lambda\alpha$. One flank flip after first order has remainder at most $U\alpha(24\alpha)^2/2=288\lambda\alpha$. A bounded root changes by at most $24J\alpha$. A bounded root can change only if its original support meets a wall gate. In particular its leftmost site is at distance at most two from a wall. Roots contributing to a given cell thus lie among its first or last four sites or within four sites outside it. The wall and flank roots satisfy the same count. Even allowing 40 possible root positions and five root terms per position gives (1). This bound also holds for roots anchored in a cell. This counting removes any dependence on the number of data sites deep inside a long interval.

For $s$ walls subtract the constant $2\lambda N_0+\nu\lambda^2s$. The resulting rotated operator is a member of the family

$$
 H=H_0+\sum_i(\lambda b_i+f_i)+\lambda\sum_j z_jV_j
     +\lambda\sum_X y_X Q_X+\sum_X y'_X R_X,\qquad H_0=\sum_i h_i.       \tag{2}
$$

Initially every multiplier is one. The estimates hold for arbitrary multipliers in $[0,1]$. This freedom lets us delete terms locally and keep the exact energies of the unaffected good runs.

## Two estimates in every ground state of (2)

Set

$$
 v=40\lambda+\phi+r_0,\qquad
 v<\Delta,\qquad \sigma=\frac{v}{\Delta-v}.
$$

Let $\psi$ be any normalized ground vector. Write $H=h_i+H_{\rm ext}+W_i$ with $H_{\rm ext}$ the sum of terms disjoint from cell $i$. The remaining interaction satisfies $\|W_i\|\le v$. Testing a $p_i$ word times an exterior ground state gives $E\le E_{\rm ext}+v$. On $1-p_i$ the decoupled matrix $h_i+H_{\rm ext}-E$ is at least $\Delta-v$. Projecting the eigenvalue equation gives

$$
 \|(1-p_i)\psi\|\le\sigma,\qquad
 \|(1-p_X)\psi\|\le\sqrt{|X|}\,\sigma,\qquad p_X=\prod_{i\in X}p_i.    \tag{3}
$$

Next replace cell $i$ in $|\psi\rangle\langle\psi|$ by its $P$ wall and all-zero data, tensor the result with the old exterior density matrix, and use the variational principle. This removes its $h_i$ and $b_i$. An incident $V_j$ has zero expectation after replacement. Before replacement its norm contribution to the expectation is at most $2\sqrt2\,\sigma\|V_j\|$, since $p_XV_jp_X=0$ on its two cells. The sum of its two incident norms is at most 4. A $Q_X$ term has expectation at most $2\sigma^2\|Q_X\|$ in either state by its bilateral vanishing on all-$P$ walls. The exterior marginals keep (3) after replacement. It follows that

$$
 \langle b_i\rangle\le p_b,\qquad
 p_b=\frac{2\phi+12\lambda\sigma+128\lambda\sigma^2+2r_0}{\lambda}.      \tag{4}
$$

For fixed controls, $\sigma=O(\lambda)$ and $p_b=O(\lambda)$. The endpoint cost can therefore be estimated even when the physical ground state is entangled with a gapless exterior. The exchange contributes to $2\phi$ in (4).

## Ground-energy response to one seam

Fix a nonzero seam $j$ with adjacent cells $i,k$. Write $P=p_i p_k$, $B_j=V_jP$ and let

$$
 C=(h_i+h_k)^{-1}B_j,\qquad G=C-C^\dagger .
$$

The inverse acts only on the two one-head, all-$P$ intervals in the range of $B_j$. This sector is invariant under $h_i+h_k$ and its energy is at least one by the per-head bound. Thus $\|G\|=\|C\|\le2$. The exact identities are

$$
 [H_0,G]=B_j+B_j^\dagger,\qquad P[V_j,G]P=2T_j,\qquad
 T_j=B_j^\dagger(h_i+h_k)^{-1}B_j.
$$

On an arbitrary head-free word the source is $(-|X_A,B\rangle+|X_B,A\rangle)\langle0,0|$ on the two flanks. At $g=0$ this gives $T_j=2F(m_i,m_k)P\Pi_{00}$, where $\Pi_{00}$ checks just these two bulk flanks. In particular the other endpoints need not be pinned. For $g\ne0$ species parity eliminates odd powers of $g$. Each unconverted one-head rail tree has degree at most two, including the switch at its endpoint, with hopping magnitudes at most one against diagonals at least four. The pair gap is therefore at least 4 for $w\le1$, and the pair conversion matrix has norm at most 2. Its resolvent series gives

$$
 \|T_j-2F(m_i,m_k)P\Pi_{00}\|
 \le c(g),\qquad c(g)=\frac{g^2}{8(1-g^2/4)}.                          \tag{5}
$$

The [boundary calculation](BOUNDARY.md) gives the sharper $w\le1/2$ bound, the sign, and the first operator coefficient. Since $2F\le1$ and $1-P\Pi_{00}\le(1-p_i)+(1-p_k)+b_i+b_k$, (3)–(5) give $|\langle T_j\rangle-2F|\le c(g)+2\sigma^2+2p_b$.

In a ground state, $\langle[H,G]\rangle=0$. Inserting (2) and $V_j=B_j+B_j^\dagger+(1-P)V_j(1-P)$ yields

$$
 \left|\langle V_j\rangle+4\lambda z_j F(m_i,m_k)\right|
 \le 4\sigma^2+32v\sigma+8r_0
             +2\lambda[c(g)+2\sigma^2+2p_b].                           \tag{6}
$$

For details, the last block of $V_j$ costs at most $4\sigma^2$. For any other $V_\ell$ touching the seam, the vacuum compression of $[V_\ell,G]$ vanishes. The two edges flip different unordered pairs of cell head parities, even on a triangle of three walls. The pins and data controls preserve all head counts. Their commutators with $G$ likewise have zero vacuum compression. The $Q_X$ terms annihilate both sides on all-$P$ wall states. For the same seam the compression is $2T_j$. For each such incident term $O$, replacing its commutator by its compression changes its expectation by at most $2\|[O,G]\|\sqrt{|X|}\sigma\le16\|O\|\sigma$, where $X$ includes the seam and the support of $O$, with $|X|\le4$. The sum of incident norms is at most $2v$. The residual commutators can be bounded directly by $8r_0$. These estimates prove (6) without resolving the payload spectrum.

Vary $z_j$ from zero to one with every other multiplier fixed. The minimum eigenvalue is Lipschitz and concave as an infimum of affine functions. At a point of differentiability, using any ground vector as a trial on both sides shows that its derivative is $\lambda\langle V_j\rangle$. This also justifies integration across crossings. Integrating (6) makes the energy change $-2\lambda^2F(m_i,m_k)$ up to

$$
 \eta_1=\lambda(4\sigma^2+32v\sigma+8r_0)
             +2\lambda^2[c(g)+2\sigma^2+2p_b].                         \tag{7}
$$

For an empty leg $V_j=F=0$ exactly. This proof is a local application of the variational ground-energy derivative. [Hellmann–Feynman and concavity, Appendix A.6–7](https://arxiv.org/pdf/physics/0411204#page=73)

The same identity locates the first nonscalar correction more precisely. Extend the order-$g^2$ return operator $J^{(2)}$ of [BOUNDARY.md](BOUNDARY.md) by zero outside the local all-$P$, no-head space and outside its active $00$ flanks. For a ground density matrix $\rho_z$ of (2) at each seam strength $z$, one has

$$
 E(1)-E(0)=-2\lambda^2F+
  2\lambda^2g^2\int_0^1 z\,{\rm Tr}(\rho_z J^{(2)})\,dz
  +O(\lambda^3+\lambda^2g^4+\lambda r_0).
$$

Indeed the commutator step in (6) first gives $\langle V_j\rangle=-2\lambda z\langle T_j\rangle$ up to $4\sigma^2+32v\sigma+8r_0$. The even series gives $T_j=2FP\Pi_{00}-g^2 J^{(2)}+O(g^4)$ with a uniform norm bound. Equation (4) permits replacing $\langle P\Pi_{00}\rangle$ by one at cost $O(\lambda)$ on this schedule. The normalized ground projector is a measurable choice of $\rho_z$. Thus the displayed $t^{12}$ correction is nonpositive, with the expectation evaluated in the actual payload state along the interpolation. No limit or uniqueness of that payload state is required.

## Canonical open runs and the cost of deleting their boundary terms

Turn off $V_j$ at each chosen cut in succession. To define identical open runs on both rings, delete the $Q_X,R_X$ terms rooted in the first or last eight cells of each part. Root terms at their physical site or the left end of their physical bond, and root each wall exchange at one of its two walls in cyclic order. In particular, delete these terms throughout every isolated single cell. A retained footprint fits inside its own run, since it spans at most eight physical sites, or at most two cells for $Q_X$. The terminal eight-cell convention also ensures that its coefficients and circuit gates are identical for identical ordered runs. This holds if a footprint wraps around a short ring, since all such roots are deleted there. No original intracell $h_i$, pins, data controls, or internal $V_j$ are removed.

At most 40 root cells per cut are charged for the deleted terms. Their $R_X$ norm costs at most $40r_0$. For $Q_X$, (3) and the two-sided zero on the all-$P$ subspace bound the expectation by $2\sigma^2\|Q_X\|$ in ground states both before and after deletion. The variational principle bounds the energy change in either direction. Thus the cut estimate in [GLUING.md](GLUING.md) holds with

$$
 \boxed{\eta=\eta_1+40(r_0+64\lambda\sigma^2)}.                         \tag{8}
$$

All the quantities in (8) are explicit. At fixed $M,D,w,u,\chi$, one has $\eta/\lambda^2\to0$ along the stated physical schedule. This includes (1), for which $\alpha/\lambda^2=t^{15/2}$. The argument bounds the higher-order errors only where a seam or its finite collar is edited. It requires no uniform expansion of the energy of an entire ring.
