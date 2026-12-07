# A periodic-sector local normal form through order twelve

December 7, 2026. **[Proved.]** Fix $n\ge1$, $M=n+2$, and a ring of $J\ge3$ cells, each consisting of a wall and the following $M$ bulk sites. Use the eight-state repeated bond with $a=4$, $0<w\le1$, $D\ge1$, express termination $0$ or $1$, and the same wall chemical shift $\nu\lambda^2$ on $P,Q$. Include the on-site field $u\tau$ on $1$ and the exchange $i\chi\tau(|10\rangle\langle01|-|01\rangle\langle10|)$ on every physical bond. All these controls are fixed as $t\downarrow0$, apart from the schedule

$$
g=t,\qquad \lambda=t^5,\qquad U=t^{-30},\qquad \tau=\lambda^2g^2=t^{12}.
$$

The result applies in particular on $\chi=\beta u$ at the finite carrier parameters in the arbitrary-$n$ leading-band theorem. The selection of this wall pattern is a separate comparison. [Physical bond and pair transfer](../d8_wall_band_20261204/DERIVATION.md) · [Physical chiral exchange](../d8_wall_band_20261204/chirality/README.md) · [Leading-band theorem](../d8_arbitrary_chirality_20261207/analytic.md) · [Wall selection](../d8_uniform_walls_20261207/README.md)

## Statement

Let $P_i$ project onto wall $P$ and a head-free data word in cell $i$. Let $Z_i\le P_i$ require both endpoints of that word to be zero. Use products $P_X,Z_X$ over the cells in a support $X$. Let $d_i$ count the occupied endpoints in $P_i$, extended by zero on $1-P_i$. Let $h_i$ comprise the wall excitation $U|Q\rangle\langle Q|_i$, all head energies, walks, switch, termination, and conversion of amplitude $g$ in this cell. Then $h_iP_i=0$, $h_i\ge\frac12(1-P_i)$ for $t\le1/2$, and $d_i\ge P_i-Z_i$. The absolute off-diagonal row sum charged to one head is at most $2+1+|g|$ against diagonal at least four. This works in every head-count sector, including cells with wall $Q$.

For each fixed $\kappa>0$ define

$$
\|\Phi\|_\kappa=\sup_i\sum_{X\ni i}e^{\kappa |X|}\|\Phi_X\|
$$

on interactions labelled by connected cell intervals, allowing multiple terms on the same support. There are constants $C,t_0>0$ depending on $\kappa,n$ and the fixed controls, independent of $J$. For $0<t<t_0$ a charge-preserving local change of basis brings the full physical operator in the specified wall sector to

$$
\begin{split}
 Js(t)I+\sum_i(h_i+\lambda d_i)
 &+\lambda\sum_X A_X+\lambda^2\sum_X B_X
 +\tau\sum_X \widehat k_X+\sum_X E_X+\sum_X R_X ,\\
 A_XP_X=P_XA_X&=0,\qquad B_XZ_X=Z_XB_X=0,\\
 \widehat k_X&=Z_X\widehat k_XZ_X,\qquad E_X=Z_XE_XZ_X .
\end{split}                                                     \tag{1}
$$

Here $A,B,\widehat k$ have finite range and bounded $\kappa$-norm. The scalar $s(t)$ and the spin-local representatives $\widehat k_X$ of the quadratic payload Hamiltonian are given below. The two errors obey

$$
\|E\|_\kappa\le C\lambda^2 g^4,\qquad
\|R\|_\kappa\le C\big(\lambda^3+\sqrt{\lambda/U}+\lambda\sqrt{\lambda/U}\big).
                                                               \tag{2}
$$

The first error acts entirely inside the pinned block on its two cells. The second can mix the global code with defects. On the stated schedule their orders are $t^{14}$ and $t^{15}$. Thus discarding both costs $o(t^{12})$ in interaction norm for each fixed $n$. Extensive operator-norm errors can grow with $J$. The relation of the exact low-energy spectrum to the code requires further control.

## Three-site wall rotation

Write $c_j=|Q\rangle\langle P|_j(L_{\rm left}+R_{\rm right})$, with $L=|X_A\rangle\langle0|-|0\rangle\langle X_B|$ and $R=|A\rangle\langle0|+|0\rangle\langle B|$. The physical three-site supports for distinct $j$ are disjoint in this pattern. Put $x=\sqrt{\lambda/U}$, $N_Q=\sum_j|Q\rangle\langle Q|_j$ and conjugate by the single layer $\prod_j\exp[x(c_j-c_j^\dagger)]$. At one wall, with $S=c-c^\dagger$ and $V=c+c^\dagger$, one has $[S,|Q\rangle\langle Q|]=-V$ and $[S,V]=2[c,c^\dagger]$. The two leading changes of $U(|Q\rangle\langle Q|+xV)$ thus give $U|Q\rangle\langle Q|+\lambda[c,c^\dagger]$, with local Taylor error $O(Ux^3)=O(\lambda x)$. Each other nonscalar term has bounded norm for fixed $n,D$, touches at most two gates and changes by $O_n(x)$. The changes have bounded cell range. The chemical shift is scalar. The exact rotated operator is consequently

$$
 H_0+\lambda V_1+\lambda^2g^2 W +J\nu\lambda^2I+R_Q,\qquad
 H_0=\sum_i h_i,\qquad V_1=\sum_j\big(2I+[c_j,c_j^\dagger]\big),
                                                               \tag{3}
$$

where $W$ contains both weak data controls in units of $\tau$, and $\|R_Q\|_\kappa=O_n(x+\lambda x)$. This step specializes the wall team's local rotations to the prescribed spacing. It retains excited $Q$ states in the full operator. [Wall rotations and local estimates](../d8_uniform_walls_20261207/SEAMS.md)

## Carrier and endpoint rotations

The following cell rotations adapt the selector team's termwise construction. The joint endpoint step here includes the physical imaginary exchange. [Local inverses and endpoint pins](../d8_uniform_walls_20261207/MICRO.md)

For a Hermitian term $T$ on $X$, set $h_X=\sum_{i\in X}h_i$, $r_X=(1-P_X)(h_X|_{1-P_X})^{-1}(1-P_X)$, and

$$
 {\cal L}_XT=r_X T P_X-P_X T r_X,\qquad
 {\cal D}_XT=P_XTP_X+(1-P_X)T(1-P_X).
$$

The inverse is on the indicated complement and has norm at most two. The anti-Hermitian generator satisfies $[{\cal L}_XT,H_0]=-T+{\cal D}_XT$. Apply both maps term by term on their original supports. Temporarily use $z$ for $\lambda$ with $g,U$ held fixed. Conjugating $H_0+z V_1+z^2g^2W$ in succession by $\exp(zS_1),\exp(z^2 S_2)$ gives the first and second coefficients

$$
\begin{aligned}
 S_1&={\cal L}V_1,& T_1&={\cal D}V_1,\\
 W_2&=[S_1,(V_1+T_1)/2]+g^2W,&
 S_2&={\cal L}W_2,\qquad T_2={\cal D}W_2.
\end{aligned}
$$

Every commutator is labelled by the union of its overlapping supports. The all-data block of $2I+[c_j,c_j^\dagger]$ counts the two occupied flanks. Subtract $d_{j-1,\mathrm{right}}+d_{j,\mathrm{left}}$ from its pinching, taking each endpoint count on its own cell with value zero outside $P_i$. The difference $A_X$ vanishes on both sides of $P_X$, and $T_1=\sum_i d_i+\sum_X A_X$.

For a term $T=(T_2)_X$ put $p_X=P_X-Z_X$, $d_X=\sum_{i\in X}d_i$, $b_X=p_X(d_X|_{p_X})^{-1}p_X$. Each nonzero denominator in this inverse is an integer at least one. Set $G_X=b_XTZ_X-Z_XTb_X$, extended by zero on $1-P_X$. Conjugate by $\exp(zG)$, where $G=\sum_XG_X$. Since $[G,H_0]=0$, the second coefficient becomes $T_2+[G,\sum_i d_i]+[G,\sum_X A_X]$. On each $X$, the first commutator cancels $p_XTZ_X+Z_XTp_X$. Each summand in the second commutator annihilates $P_Y$ on both sides of its union $Y$, since $G_X$ preserves $P_Y$. Each retained second-order term is now block diagonal on $Z_Y$.

The exchange between a zero endpoint and an adjacent occupied bit has a nonzero matrix element out of $Z_i$. Its contribution to $zG$ at $z=\lambda$ is of order $\lambda g^2=t^7$, obtained by dividing its physical strength $t^{12}$ by the endpoint pin $t^5$. The pair-return contribution to this endpoint rotation is also $O_n(\lambda g^2)$ because its $g=0$ data block is diagonal and its linear coefficient vanishes, as shown below. For example, the two exchange-only excursions from the word $0\,1\,0$ to $1\,0\,0$ and $0\,0\,1$ in the pin Hamiltonian give a combined second-order energy $-2\chi^2\tau^2/\lambda= -2\chi^2t^{19}$.

For uniform control of the tails, all three cell generators have a fixed range $r$ and bounded $\kappa$-norm, uniformly in $J$, $U\ge1$, $|g|\le1/2$. Enlarge $r$ to cover all seeds, including $R_Q$. For two finite-range interactions of ranges $r_1,r_2$, summing only intersecting pairs gives

$$
 \|[A,B]\|_\kappa\le2(r_1+r_2)\|A\|_\kappa\|B\|_\kappa .
$$

Indeed the cell marked in the definition of the norm can lie in either support, and the exponential weight on the union is at most the product of the two weights. After $k$ commutators the range is at most $(k+1)r$, so their norm is bounded by $(2r)^k(k+1)!$ times the product of the input norms. For an ordered product of exponentials with parameters $\zeta_\ell$ and generators $S_\ell$, summing by total commutator count bounds its action on a finite-range seed by $(1-2r\sum_\ell|\zeta_\ell|\|S_\ell\|_\kappa)^{-2}$ times the seed norm. This applies on a complex disk in $z$ of fixed positive radius. To bound the conjugated $H_0$ minus $H_0$, telescope the three exponentials and integrate their first commutators with $H_0$. Those commutators are the bounded off-diagonal parts of $-V_1,-W_2$, and zero. In particular the $U$-sized norm of $H_0$ does not enter the Taylor bound. Cauchy's bound on that disk gives $O_n(\lambda^3)$ after second degree. The dressed $R_Q$ is bounded by a constant times its norm in (3). This proves the estimate for $R$.

## The second-order data block

Write $v_j=2I+[c_j,c_j^\dagger]$. Its action from all data into the excited space is the pair source $S=(-|X_A,B\rangle+|X_B,A\rangle)\langle0,0|$ on the two flanks, with the other data untouched. On the all-data block, each commutator $[({\cal L}v_i),({\cal D}v_j)]$ compresses to zero. In the remaining commutators, different walls have zero compressed cross terms. Each source produces one head on each of its two adjacent cells, the resolvents preserve each cell's head count, and for $J\ge3$ two distinct walls use different unordered cell pairs. The only surviving part from the ports is therefore, term by term, the negative same-wall return

$$
 -S^\dagger K(g)^{-1}S,\qquad K(g)=K_0+gV_{\rm c},
$$

on the two one-head, wall-$P$ cells. Here $V_{\rm c}$ is the sum of the two unit-amplitude conversion operators. Endpoint pinching leaves its compression on the zero-endpoint words intact. At $g=0$ the ordered data are preserved and the pair return is $-2F$ times the projector onto two zero *source* flanks, including on data with either outer endpoint occupied. Species parity $(-1)^{N_A+N_{X_A}}$ is $-1$ on the range of $S$, commutes with $K_0$, and reverses $V_{\rm c}$. Hence the entire return is even in $g$, also before endpoint pinning. For an explicit bound, $K_0\ge2I$ by the row estimate, $\|V_{\rm c}\|\le2$, and $\|S\|\le\sqrt2$. The even Neumann series after its $g^2$ term has norm at most $g^4/(1-g^2)$. The two-cell supports then give the $E$ bound in (2). [Unrestricted return and sharper norm bound](../d8_uniform_walls_20261207/BOUNDARY.md)

For the coefficients, take the single-head tree $h$ with ordinary sites $D_0,\ldots,D_{M-1}$, express sites $X_0,\ldots,X_{M-1}$, diagonals $a,a+D$, respective hops $-w,-1$, left switch $-1$, and the chosen extra termination on $X_0$. Define

$$
 \begin{gathered}
 R_2=(h\otimes I+I\otimes h)^{-1},\quad v=|X_{M-1},D_0\rangle,\quad
 y=R_2v,\quad F=\langle v,y\rangle,\quad \Pi_j=|D_j\rangle\langle D_j|,\\
 l_j=(\Pi_j\otimes I)y,\quad r_j=(I\otimes\Pi_j)y,\qquad
 c_2=-\sum_{j=0}^{M-2}\big(\langle l_j,R_2l_j\rangle+\langle r_j,R_2r_j\rangle\big),\\
 T_{ij}=-2\langle l_{i+1},R_2r_j\rangle,\quad 0\le i,j<n,\qquad
 s(t)=\lambda^2(\nu-2F)+\tau c_2 .
 \end{gathered}
$$

Here the order-$g^2$ return is $-(V_{\rm c}K_0^{-1}S)^\dagger K_0^{-1}(V_{\rm c}K_0^{-1}S)$. Removing the sign of each $A,X_A$ walk by ordered-data prefix parity makes the two conversions in one cell contract to the scalar trace $c_2$. Its sum includes the outer zero on each tape, which can be flipped and restored virtually. One conversion on each cell gives the two source orderings and their intercell Jordan–Wigner sign. The unconsumed left tape begins with its outer zero, giving the index $i+1$, while the right tape ends with its outer zero. This is the physical-word evaluation of the quadratic return. [Signed word derivation](../d8_wall_band_20261204/DERIVATION.md) · [Scalar trace and endpoint slice](../d8_uniform_walls_20261207/BOUNDARY.md)

On the code, $\sum_X\widehat k_X$ has Bloch symbol

$$
 e^{ik}T+e^{-ik}T^{\mathsf T}+uI+i\chi\,{\sf J},\qquad
 {\sf J}_{j,j+1}=1,\qquad {\sf J}_{j+1,j}=-1
$$

with all other entries of ${\sf J}$ zero. The finite-ring spin representatives are supported on a cell or two adjacent cells. In global fermion coordinates the closing term has the usual parity-dependent twist. Extend each representative by zero outside $Z_X$. In each second-order term subtract its scalar times $I_X$ and split the resulting operator into its $Z_X$ and $1-Z_X$ diagonal blocks. The latter are $B_X$ in (1), with bounded norms. In the former blocks the leading hopping and the physical controls give $\tau\widehat k_X$ and the higher even returns give $E_X$. This yields all of (1).

## Charge and verification

The physical on-site charges in the order $0,1,A,B,X_A,X_B,P,Q$ are $0,2,-1,1,-1,1,0,1$. The wall maps $c_j$ conserve their sum, including the $Q$ charge. The walks, conversion, direct exchange, projectors and reduced inverses also conserve it. Every local generator, its conjugation, and the two errors can therefore be chosen charge neutral. On $\prod_i Z_i$ the charge is exactly twice the number of occupied payload bits. Any virtual return from this code back to it preserves total payload number to every order. Excursions can exchange charge between a payload, its endpoints and the auxiliary letters before returning.

The normal-form researcher (OpenAI Codex, launched as gpt-6.2-astra with max reasoning) derived (1)–(2). The independent auditor checked the three-site wall layer, the labelled-support commutator bound, endpoint rotation, defect annihilators and even return. The coefficient researcher and auditor separately flagged the direct endpoint exchange for inclusion. The normal-form researcher also reproduced the existing full-Fock-space word checks at $n=1,2$ using the project Python. The respective largest $|T_{ij}|$ at $w=1/2,D=1$, zero termination, were $2.70634\times10^{-10}$ and $4.86055\times10^{-12}$. The unequal-cell word checker with unit termination reproduced its archived JSON byte for byte. Run the commands below from the repository root. Both checks use local CPU only. [Small-word check](../d8_wall_band_20261204/check_words.py) · [Boundary check](../d8_uniform_walls_20261207/boundary_check.py)

~~~sh
python3 contrib/d8_wall_band_20261204/check_words.py
python3 contrib/d8_uniform_walls_20261207/boundary_check.py --output /tmp/d8-boundary.json
cmp /tmp/d8-boundary.json contrib/d8_uniform_walls_20261207/boundary_checks.json
~~~
