# The nine-state chain and a fermionic torus partition function

## 1. What is reduced [proved]

Fix \(n\), put \(b=n+1\), and take \(L=bM\). There are two separate issues.

(i) One can integrate out the excited states for the partition function. The result below is an equality of finite traces with a sum of four integrals involving only \(n\) complex Grassmann fields per cell and time step. The time step \(\tau\) in units of the logical energy is fixed. The interaction tends to zero in an exponentially weighted space and time norm. In particular, there is no auxiliary interaction left to be controlled in proposition P.

(ii) Even for free fermions one must keep the positions of the last occupied levels. The vacuum Casimir energy by itself generally gives the wrong \(1/L\) term. Sections 10 and 11 give the finite size statement, with the interacting part conditional on P in section 9.

Sections 2 and 3 give the microscopic input, including the signs. Section 4 uses two local rotations. Sections 5 through 8 give the exact integration. There is no infinite order rotation in the proof.

### The bond and the selected sectors [proved]

I use the bond of [model.py](_bg/markerless_all_n_20261118/model.py) with the on-site energy split equally between adjacent bonds. Here is the definition in words and matrix elements. There are four data letters \(L_a,R_a\) with \(a=0,1\), and five heads \(W,A,B,X_A,X_B\). Write \(s=A,B\), \(z_A(a)=(-1)^a,z_B(a)=1\). The following arrows denote matrix entries from left to right. Add their Hermitian conjugates.

\[
\begin{array}{lc}
 W R_a\to L_a W & -q\\
 s R_a\to L_a s & -w z_s(a)\\
 X_s R_a\to L_a X_s & -e^{i\phi_s}z_s(a)\\
 y s\to y X_s,\quad y\notin L & -1\\
 s y\to X_s y,\quad y\notin R & -t_d e^{i\psi_s}\\
 A R_1\to B R_0 &g\\
 WW\to X_A B,\quad WW\to X_B A &\lambda e^{-i\pi/4},\quad\lambda e^{i\pi/4}.
\end{array}
\]
Here \(L,R\) in membership tests are the two sets of data letters. There is a diagonal \(-1\) on \(yW\) for \(y\notin L\). Each head costs \(\nu\), each charged head an additional 3, and each \(X_s\) another \(D\). Each \(L_1\) costs \(h_L\), where the subscript denotes the letter, independent of ring length. Take \(K=0\),
\[
 (\phi_A,\phi_B,\psi_A,\psi_B)=(\pi/(2n),0,\pi,\pi/2).
\]
The charges are \(2a\) on data, 0 on \(W\), \(-1\) on \(A,X_A\), and \(+1\) on \(B,X_B\). Each arrow preserves their sum. The Hamiltonian is Hermitian and one-site translation invariant with physical \(d=9\).

For the boundary variable \(B_i=1_{\{x_i\notin L\}}1_{\{x_{i+1}\notin R\}}\), moving a head keeps the central bond at zero and both exterior tests unchanged. The same three bonds preserve the indicators of \(LR\). The other moves preserve the types entering the tests. Between successive boundaries a head forces an \(R\) run to its right and an \(L\) run to its left. With no head the interval is a nonempty \(L\) run followed by a nonempty \(R\) run. With no boundaries at all the ring is all \(L\) or all \(R\). Thus the live cells are full tensor factors of the form \(L^* H R^*\) with one head, including a head alone. The switch, bias and closing link see fixed context tests at the ends. Only the ports couple cells.

Here and below \(0<q\le1/4,\ 0<w\le1/2,\ |t_d|,|g|\le1/4,\ D>0,\ h_L\ge0\). For \(m\) data letters the \(W\) clock on \(0,\ldots,m\) is
\[
 H_v(m)=-q\,{\rm Adj}-|0\rangle\langle0|,\quad
 H_v(m)+(1+q^2)I=B^*B ,
\]
with \(B\) upper bidiagonal of diagonal \(q\) and superdiagonal \(-1\). For the smallest eigenvalue \(E_m\) of \(B^*B\),
\[
 (1-q^2)^2q^{2m+2}\le E_m\le q^{2m+2}.
\]
Indeed \(B^{-1}_{ij}=q^{-1-j+i}\) for \(i\le j\), zero otherwise. Sum its squared entries and use \(\sum_{l\ge0}(l+1)q^{2l}=(1-q^2)^{-2}\). For the upper bound use \(v_j\propto q^j\). A vector with first component zero has \(H_v\) expectation at least \(-2q\), while the minimum is at most \(-1\). This gives a gap at least \(1-2q\) when \(m\ge1\). The normalized ground vector can be taken positive by the signs of the hops and the recurrence. At fixed \(m\) it has \(v_j=q^j(1+O(q^2))\), by solving backwards from \(v_{m+1}=0\) for the ratios \(v_j/v_{j-1}=q/(-e_v-qv_{j+1}/v_j)\), \(e_v=E_m-1-q^2\).

Choose
\[
 \nu=1+q^2-(n+2)E_n,\quad e_*=-E_n,\quad
 \gamma=E_{n+1},\quad B_p=\sqrt{2}|\lambda|.
\]
The charged hopping row sum is at most \(2+|t_d|+|g|\), including a possible double end switch at \(m=0\). The positive readout vanishes on zero bits. Thus the isolated minimum is \(E_m-(n+2)E_n\). Its excess above \(e_*(m+1)\) is \(E_m+(m-n-1)E_n\). Since \(E_{m+1}/E_m\le r=q^2/(1-q^2)^2\le16/225\), for \(m=n-k<n\) this is at least \((r^{-k}-k-1)E_n>E_n\). For \(m=n+1\) it is \(\gamma\), for \(m\ge n+2\) at least \(E_n\), and for \(m=n\) zero. Inert cells have excess at least \(2E_n\).

For completeness the comparison at nonzero \(\lambda\) uses the exact energy. Let \(A_j\) minimize an open run of \(j\) selected cells, retaining their intracell terms. A join costs at most \(B_p\) in either direction by the norm of the port. Comparing \(A_{jk}/(jk)\) with both \(A_j/j\) and \(A_k/k\) gives a common limit \(u\) and \(|A_j-ju|\le B_p\). With \(e=u/b\) the closed energy obeys \(|S_M-eL|\le2B_p\). The zero-bit product gives \(e\le e_*<0\). Cut the ports incident to \(r_d\ge1\) nonselected cells. At most \(2r_d\) cuts and at most \(r_d\) selected runs cost at most \(3B_p r_d\). Subtract \(S_M\) to get an excess at least \(r_d(\gamma-5B_p)\). Rings without boundaries have energy at least zero. This proves separation of all competing sectors for \(5B_p<\gamma\) in the large compatible rings of interest. There are \(b\) translates of the selected sector, with identical spectra. The comparison is the one in [DEFECTS.md](_bg/markerless_uniform_matching_20261118/DEFECTS.md).

Subtract \(M b e_*\) in one translate. The remaining Hamiltonian has the form
\[
 H_0+\lambda V+\lambda^2 F,\qquad H_0=\sum_x h_x(g),\quad
 h_x P_x=0,\quad h_x\ge\delta Q_x,\quad \delta=1/2,\quad Q_x=1-P_x .
\]
Here \(P_x=|v,W\rangle\langle v,W|\otimes I_{\rm bits}\), \(m=n\), at zero field. The orthogonal complement includes every excited \(W\) clock and all charged heads. \(V\) is the sum of unit ports. With \(v\) from this clock put
\[
 \gamma_i=\sum_{j>i}v_j^2,\quad \zeta=v_0^2 v_n^2,\quad
 s_0=\zeta D^{-2b},\quad W=\lambda^2g^2s_0,\quad
 h_L=W\epsilon/q^2,\quad F=(g^2s_0\epsilon/q^2)\sum_x N_{L_1,x}.
\]
\(W\) in energy formulas denotes the logical scale. The readout is positive, and \(P_x N_{L_1,x}P_x=\sum_i\gamma_i n_i\) on the code because precisely the bits to the left of the head are read. The cell dimension is \(5b\,2^n\). We use the tensor coordinates of an auxiliary label of size \(5b\) and \(n\) bits, only within this sector.

## 2. The two-cell operator [proved]

Use the inverse of \(H_0\) off its zero space on a finite support, denoted by \(R_*\). Section 4 shows how the second coefficient arises in an exact local change of frame. Its code value is \(PFP-PVR_*VP\). On rings with \(M>2\) the returning port is on the same edge since it must remove both charged heads.

For the inverse between two ports first set \(g=0\). In the charged cell conjugate by the diagonal sign \((-1)^{\sum_{i<j}n_i}\) on species A, including \(X_A\), at position \(j\). Also multiply the \(X_s\) coordinates by \(e^{-ij\phi_s}\). This removes the hopping signs and phases and gives both species the graph \(H_c\) with vertices \(D_0,\ldots,D_n,X_0,\ldots,X_n\). The diagonals are \(a=3-e_v\ge4\) and \(a+D\), the path hops are \(-w,-1\), the left edge is \(-1\), and \((H_c)_{X_n,D_n}=-i t_d\). The last equality uses \(\psi_s-n\phi_s=\pi/2\). No conversion takes place at \(D_n\).

Let \(l_i,r_j\) be the ordinary bit lowering matrices with the prefix parity string within their respective cells. They commute between cells. Put \(P_l=(-1)^{N_l}\). The joint CAR annihilators are \(l_i,P_l r_j\) in that order. The conversion \(A\to B\) at \(D_i\) carries the within-cell annihilator, and \(B\to A\) its adjoint. On the source \(X_n,D_0\), the AB and BA components in units of \(v_n v_0 e^{i\pi/4}\) are \(-P_l,1\). In fact \(e^{-i\pi/4}e^{-in\phi_A}/e^{i\pi/4}=-1\).

Define
\[
 R=(H_c\otimes I+I\otimes H_c)^{-1},\quad
 x=R|X_n,D_0\rangle,\quad U_i=(\Pi_i\otimes I)x,\quad V_j=(I\otimes\Pi_j)x,
 \qquad \Pi_i=|D_i\rangle\langle D_i|.
\]
Use \(U,V\) with these columns in matrix formulas. Two conversions in the left cell give \(l_i^\dagger l_j,l_i l_j^\dagger\) from AB, BA respectively, with the same matrix \(U^\dagger R U\) and common minus sign from the inverse term. The two \(P_l\)'s cancel through an even product. On the right the order of species is exchanged and the matrix is \(V^\dagger R V\). Anticommuting the second monomial gives a scalar and the negative transpose. For transfer from right to left start in BA and end in AB. The two orders of conversions give the same bit matrix \(-P_l l_i^\dagger r_j=l_i^\dagger P_l r_j\) with amplitudes \((U^\dagger R V)_{ij}\) and its conjugate. This gives, apart from scalars, the following hopping and total on-cell matrices in units \(\lambda^2 g^2\zeta\),
\[
 T=-2\,{\rm Re}(U^\dagger R V),\qquad
 B_0=-2i\,{\rm Im}(U^\dagger R U+V^\dagger R V).
\]
Consequently the dimensionless free symbol in units \(W\), with \(e^{ikx}\) for one-particle waves, is
\[
 h(k)=D^{2b}(T e^{ik}+T^t e^{-ik}+B_0)+F_d,\qquad
 F_d=\epsilon\,{\rm diag}(\gamma_i/q^2).                                      \tag{1}
\]
The spin version of a local even CAR operator uses the interval's own left-to-right order, including at a seam. Denote the resulting sum for (1) by \(H_f^{\rm spin}\). It has zero vacuum scalar.

The zero-conversion term is scalar because the species propagate identically and each source parity squares to one. Odd orders vanish since each conversion changes the bit number by one and a returning history has zero net bit change. The source norm is \(\sqrt{2\zeta}\), the conversion sum has norm at most 2 and \(\|R\|\le1/4\) by the graph row sums at \(g=0\) (at each endpoint count its one path hop and one switch or closing edge). Thus the remaining full operator per edge at second port order, without \(\lambda^2\), is bounded by
\[
 (2\zeta/4)\sum_{j\ge2}(|g|/2)^{2j}
 =\frac{\zeta g^4}{32(1-g^2/4)} .                                           \tag{2}
\]
This calculation uses no one-particle truncation.

## 3. Choosing the free symbol [proved]

This section spells out the finite input of [DERIVATION.md](_bg/markerless_all_n_20261118/DERIVATION.md) and [MOMENT_SIGN.md](_bg/markerless_all_n_20261118/MOMENT_SIGN.md). In addition to simple roots and pair separation we arrange \(h(0)<0,\ h(\pi)>0\) and \(n\) positive roots of positive slope and \(n\) negative roots of negative slope. Equal magnitudes of some velocities are allowed.

### Delay and flux

Write \(A=aI-w\,{\rm Adj}\) on \(0,\ldots,n\), \(C_D=(a+D)I-{\rm Adj}\) on the express path, and use causal convolution in time. Define
\[
 f_i=(e^{-A\cdot})_{0i}*(e^{-A\cdot})_{i0},\qquad
 \Gamma_{ij}=\int_0^\infty f_i f_j\,ds,\qquad Q_{ij}=\int_0^\infty f_i' f_j\,ds.
\]
The different lowest powers \(w^{2i}s^{2i+1}/(2i+1)!\) give \(\Gamma>0\), and \(Q^t=-Q\). At \(t_d=0\) the graph is real. At fixed total propagation time \(s\) between the ports each conversion time on its own rail ranges over \([0,s]\). The two orders partition the square, as seen by writing each of the three inverses as a time integral. Thus \(T_{ij}\) is minus the integrated product of the two return filters, from \(X_n\) via \(D_i\) and from \(D_0\) via \(D_j\).

For clarity, in time let \(G\) denote the data block of \(e^{-H_c s}\) at zero closing link and \(G_0=e^{-As}\). Eliminating the express block by variation of constants gives
\[
 G=G_0+G_0*(|0\rangle\langle0|K_{00})*G,\quad K=e^{-C_D s}.
\]
The data column from \(X_n\) is \(G_{\cdot0}*K_{0n}\). In Laplace space \(K_{0n}\) has transform \(1/\det(C_D+z)\), by the endpoint cofactor. Hence \(D^{2b}\) times the left filter is the right-type filter \(G_{0i}*G_{i0}\) convolved with \(D^{2b} K_{0n}*K_{0n}\). This kernel has mass \(1+O(D^{-1})\), normalized first moment \(2b/D+O(D^{-2})\), and second moment \(O(D^{-2})\), by factoring the determinant into \(b\) positive rates. The mass has an expansion in \(1/D\).

Here are error estimates for these replacements. In \(L^1\), \(K_{00}\) has mass \(D^{-1}+O(D^{-2})\) and first moment \(O(D^{-2})\), from the spectral sum. Convolution with it on a causal function of bounded variation differs from multiplication by its mass in \(L^1\) by at most the variation times the first moment. Iterating the equation for \(G\) therefore gives \(G=G_0+D^{-1}G_0*(|0\rangle\langle0|G_0)+O_{L^1}(D^{-2})\). The tail after one insertion is bounded by a geometric series since \(\|G_0\|_1\|K_{00}\|_1=O(D^{-1})\), using integrated matrix norms. All blocks are bounded in supremum norm. Products under convolution give the corresponding filter expansion in \(L^1\) with bounded suprema. For the leading filter the first translation correction is \(-s_{\rm delay} f_i'\) with \(L^1\) error bounded by \(s_{\rm delay}^2{\rm Var}(f_i')/2\). The filter vanishes at zero and its extended derivative has finite variation. The first subleading filter needs only the first moment bound. Corrections common to both filters and the mass correction are symmetric in \(i,j\). This proves, for a real symmetric \(S\),
\[
 D^{2b}T(0)=-\Gamma+D^{-1}(S+2bQ)+O(D^{-2}).                               \tag{3}
\]

Set \(\eta=t_d D^n\). Conjugation at reversed \(\eta\) shows \(T\) is even and \(B_0\) odd. On the low product graph let \(R_0=(A\otimes I+I\otimes A)^{-1}\), \(x_c=R_0|c,0\rangle\) for \(c=0,n\). Use \(U_c,V_c\) for the column restrictions of \(x_c\) as in section 2, now on this graph. Then
\[
 \partial_\eta[D^{2b}B_0](0)=2i B+O(D^{-1}),\qquad
 B= U_0^t R_0 U_n-U_n^t R_0 U_0+V_0^t R_0 V_n-V_n^t R_0 V_0 .               \tag{4}
\]
To see the error order, elimination at nonzero link uses the matrix of couplings from express to data with signs reversed,
\(J_c=|0\rangle\langle0|-it_d|n\rangle\langle n|\).
The return self-energy kernel is \(J_c K J_c^*\), and the source kernel \(J_c K|n\rangle\). At zero link the derivative of the former has \(L^1\) norm \(O(D^{-n-b})\), since it uses the endpoint entry. The latter, multiplied by \(D^b\), is a unit impulse at 0 in the data coordinate with time mass \(1+O(D^{-1})\) and first moment \(O(D^{-1})\). Its derivative is \(-i D K_{nn}|n\rangle\), giving the same estimates after removing \(-i\). In the left double conversion the outer two time factors use these source columns and their adjoints, the middle uses \(G\), and the spectator is the \(00\) return at the sum of the times. After convolution the source errors are \(O(D^{-1})\) in \(L^1\) by the variation bound. The replacement of the spectator by its low value also holds in supremum norm to \(O(D^{-1})\) by its integral equation. The three independent time integrals are then bounded by products of \(L^1\) norms. In the right double conversion the spectator is the diagonal \(X_n\) return, real and even, bounded by one. Differentiating the data propagators gives \(O(D^{-n-b})\) before multiplying by \(D^{2b}\). For this last estimate one needs one more suppression. Each differentiated data propagator contains a convolution of two bounded data propagators around \(\partial_\eta(J_c K J_c^*)\). In the \(X_n\) return the direct term decays as \(e^{-(D+a-2)s}\), so the three time integrals against it gain powers of \(1/D\). The indirect term contains two \(K_{0n}\)'s and has supremum \(O(D^{-2b})\). More explicitly the differentiated data propagator has supremum \(O(D^{-n-b})\) by one \(L^1\) and one supremum bound on \(G\), so the direct term costs \(O(D^{-n-b-3})\). Thus the right derivative is \(O(D^{-1})\) or smaller after scaling. In the limiting formula \(V_0^tR_0V_n\) is symmetric since the left spectator depends only on the total time and the right path can be reversed. These facts give (4), with the sign from differentiating the source ket \(-i|n\rangle\) and its bra.

For \(i<j\) the shortest walk in the first \(U\) entry visits \(0,i,j,n\) in that order on the first coordinate and stays at 0 on the second. Expanding the three inverses about \(2a I\) gives one such term. Reverse order costs at least two extra hops, and parity forbids \(n+1\) hops. Hence
\[
 B_{ij}=w^n/(2a)^{n+3}+O(w^{n+2}).                                         \tag{5}
\]

### Splitting opposite pairs

Let \(F_d x_j=\rho_j\Gamma x_j\) with the \(x_j\) real and \(\Gamma\)-orthonormal, roots ordered by decreasing \(\rho_j\). We will have \(0<\rho_j<1/2\), all distinct. At infinite \(D\) and zero loop the congruence by these columns gives \(\rho_j-2\cos k\). For large finite \(D\) let \(\sigma_j\) be the sum of the two root angles continued from \(\pm\arccos(\rho_j/2)\). The terms \(4ibQ\sin k/D,2i\eta B\) give
\[
 \partial_\eta\sigma_j(0)=A_j/D+O(D^{-2}),\qquad
 A_j=-16b\sum_{\ell\ne j}
 \frac{(x_j^t Q x_\ell)(x_j^t B x_\ell)}{\rho_j-\rho_\ell}.                \tag{6}
\]
Indeed the first eigenvector correction in coordinate \(\ell\) is the \(\ell j\) perturbation divided by \(\rho_j-\rho_\ell\), by the eigenvalue equation. Taking twice the real part against the other perturbation gives \(16b\sin k\) times the summand in the eigenvalue, at mixed order. Divide by \(-2\sin k\) for the root and add both roots. A real correction from \(S\) and an imaginary skew correction to (4) on a real vector have zero contribution. The diagonal loop expectation vanishes at infinite \(D\) for all \(k\), so evaluating at the displaced tree root does not give another first-order term. Congruence preserves the zeros. Physical slopes below are computed in the original Euclidean metric.

### Why the coefficients in (6) separate for every n

Take \(q=(wu)^2,\ c=2a,\ \omega=w/c,\ U=cu\). Temporarily divide coordinate \(i\) on both sides of each form by \(\omega^{2i}\). The scaled forms of \(c^3\Gamma,c^2 Q,c^3 B\) as \(w\to0\) are
\[
 C+O(\omega^2),\quad Q^0+O(\omega^2),\quad
 \omega^{6-3n}(J_0+O(\omega^2)),
\]
where
\[
 C_{ij}=\frac{(2i+2j+2)!}{(2i+1)!(2j+1)!},\quad
 Q^0_{ij}=C_{ij}\frac{i-j}{2(i+j+1)},\quad
 (J_0)_{n-2,n-1}=1,\quad (J_0)_{n-1,n-2}=-1
\]
and other entries of \(J_0\) vanish. The filter expansion after \(t=cs\) starts with \(c^{-1}\omega^{2i}e^{-t/2}t^{2i+1}/(2i+1)!\). Higher terms have two more powers of \(w\), by the path expansion, whose series and derivatives are integrable in the products for small \(w\) by exponential decay. This gives the first two forms by integration. The largest \(i+j\) among nonzero skew entries in (5) gives the third. The scaled field is \(\epsilon\,{\rm diag}(U^{4i}(1+O(q^2)))\).

First take \(u\downarrow0\) at fixed small \(w>0\). Write \(C_w\) for the scaled \(c^3\Gamma\) in this limit. Let \(v_j(w)\) be supported on \(j,\ldots,n-1\), with entry 1 at \(j\), orthogonal for \(C_w\) to all later coordinates, and \(d_j(w)=v_j(w)^t C_w v_j(w)>0\). The eigenvalues have
\[
 \rho_j=\epsilon c^3 U^{4j}(1+o(1))/d_j(w).
\]
Indeed uniform upper and lower bounds on the positive metric compare the ordered eigenvalues to \(U^{4j}\) by the variational principle. In the equation divided by \(U^{4j}\), earlier components of a normalized vector tend to zero, and later rows impose the stated orthogonality. The \(j\) row fixes the coefficient since \((C_w v_j(w))_j=d_j(w)\). The vectors in the scaled coordinates converge up to sign to \(c^{3/2}v_j(w)/\sqrt{d_j(w)}\) with \(c\) at \(u=0\). This also shows that no simplicity assumption was needed to obtain the asymptotic separation.

For \(j<n-1\) only \(\ell>j\) contributes at order \(U^{-4j}\) in the sum of (6). In that coefficient now take \(w\downarrow0\). Removing the common factor \(\omega^{6-3n}/(\epsilon c^2)\) leaves the limit
\[
 L_j=\sum_{\ell>j}(v_j^t Q^0 v_\ell)(v_j^t J_0 v_\ell)/d_\ell ,
\]
where \(v_j,d_j\) use \(C\). The last branch has the opposite of the \(n-2\) leading term by antisymmetry in \(j,\ell\) of the summand in (6).

Here is the sign proof. Put \(P_j(t)=\sum_i v_{j,i}t^{2i+1}/(2i+1)!\). Their Gram matrix for \(e^{-t}dt\) is \({\rm diag}(d_j)\). With \(x=t^{-2}\), the polynomials \(R_m(x)=t^{-(2n-1)}P_j(t)\), \(m=n-1-j\), are orthogonal with positive leading coefficients for \(d\mu=x^{-2n-1/2}e^{-1/\sqrt x}dx/2\). Moments through \(2n-1\) exist. Their zeros are positive and strictly interlace. In fact multiplication by \(x\) in the orthonormal basis is positive and tridiagonal by orthogonality, with positive subdiagonal by leading coefficients. Expansion of the successive principal determinants gives the three-term recurrence of the monic polynomials. The zeros of consecutive determinants strictly interlace by the recurrence (at each zero the next determinant is minus a positive multiple of the preceding one), and positivity places them above zero.

For \(m>k\) and \(s>0\), division by \(x+s\) and orthogonality give
\[
 \int\frac{R_m R_k}{x+s}\,d\mu
 =\frac{R_k(-s)}{R_m(-s)}\int\frac{R_m^2}{x+s}\,d\mu .
\]
Thus the sign is \((-1)^{m+k}\). Integrate against \(s^{-1/2}ds/\pi\) to insert \(x^{-1/2}\), or first use \(x/(x+s)=1-s/(x+s)\) to insert \(x^{1/2}\) with the opposite sign. The two scalar integral formulas follow by \(s=x y^2\). The corresponding weighted absolute products are integrable from the degrees and the density.

Write \(tP'_j=\sum_\ell A'_{j\ell}P_\ell\) and \(N_{j\ell}=\int P_jP_\ell e^{-t}dt/t\). The matrix \(A'\) is upper triangular of diagonal \(2j+1\). For \(j<\ell\), integrating \((tP_jP_\ell)'e^{-t}\) gives \(A'_{j\ell}d_\ell=\int(t-1)P_jP_\ell e^{-t}dt\). Its sign is \((-1)^{j+\ell}\), and \(N_{ji}\) has sign \((-1)^{j+i+1}\) for \(i\ne j\), by the two insertions. Since \(Q^0\) is the form \(\int (P'_j-P_j/2)P_\ell e^{-t}dt\) in this polynomial basis after the vector change, integration by parts gives
\[
 v_j^t Q^0 v_\ell=-\sum_{i\ge\ell}N_{ji} A'_{\ell i}\quad(j<\ell).
\]
Every summand including the minus sign has sign \((-1)^{j+\ell}\). On the other hand \(v_j^t J_0 v_\ell\) is a positive factor times
\(R_m(0)R_k(0)[R'_m(0)/R_m(0)-R'_k(0)/R_k(0)]\).
The bracket is negative since the sum of reciprocal zeros strictly increases with degree by interlacing. This gives the opposite sign. In particular all \(L_j<0\).

Choose \(w\) small enough to keep these signs, then \(u\) small enough for the different powers in (6) to separate the first \(n-1\) coefficients and for the final one to have opposite sign. We can impose \(\rho_{j+1}/\rho_j<1/32\). The factor \(\epsilon\) is still free since it multiplies all \(\rho_j\) and divides all \(A_j\). Choose it small and positive. For the limiting roots \(\pm(\pi/2-\arcsin(\rho_j/2))\), a difference of roots or of two pair sums has a constant part that is a multiple of \(\pi/2\). If this part vanishes modulo \(2\pi\), any nonzero linear combination of the \(\rho_j\) with integer coefficient one-norm at most four is dominated by its earliest nonzero term (the rest have magnitude at most \(3/32\) of that \(\rho_j\)). The cubic remainders cannot cancel it for small \(\epsilon\). A zero coefficient vector for different unordered pairs occurs only for two opposite pairs. The nonzero constant parts stay separated as well.

Choose finite \(D\) large. The simple roots and strict comparisons persist at zero loop. By (6) the opposite sums have distinct derivatives, so a sufficiently small fixed positive \(\eta\) separates them and keeps all other strict inequalities. Simplicity and signs persist by continuity, and there are no extra roots since \(z^n\det h(k)\), \(z=e^{ik}\), has degree at most \(2n\). For \(n=1\) skip all comparisons of different opposite pairs. One may use the same large \(D\) and small positive field and loop since the scalar tree has two simple roots near \(\pm\pi/2\) with nonzero field splitting the repeated-point sums. This finishes the choice of (1). It precedes the choices of \(g,\lambda\).

## 4. A rotation to second order [proved]

For interactions on cell intervals define
\[
 |\Phi|_k=\sup_x\sum_{I\ni x} e^{k|I|}\|\Phi_I\| ,
\]
using the full operator norm and summing separate labeled contributions if needed. All bounds below are available for any preassigned finite \(k\) by subsequently making the couplings small. They hold on the line and on large rings with cyclic intervals. The proof uses only the finite recursion of [UNIFORM.md](_bg/markerless_uniform_matching_20261118/UNIFORM.md). We give the estimates needed here.

Write \(P_I=\prod_{x\in I}P_x,\ Q_I=1-P_I,\ R_I=Q_I H_{0,I}^{-1}Q_I\) with inverse on the complement. For a Hermitian term \(O_I\) set
\[
 S(O_I)=R_I O_I P_I-P_I O_I R_I .
\]
This is anti-Hermitian, has norm at most \(\|O_I\|/\delta\), and its commutator with \(H_0\) is minus the two off-diagonal blocks of \(O_I\). Conjugate first by \(\exp(\lambda S_1)\) using the sum for the individual ports. Use the same rule on each interval of
\[
 O_2=F+[S_1,V]+\tfrac12[S_1,[S_1,H_0]]
\]
and conjugate by \(\exp(\lambda^2 S_2)\). These are actual unitaries in finite volume. They preserve charge term by term. The result is
\[
 H_0+\lambda D_1+\lambda^2 D_2+R_{\ge3},\qquad
 |R_{\ge3}|_k\le C_k |\lambda|^3,                                             \tag{7}
\]
where \(D_j\) is locally pinched into \(P_I,Q_I\), and \(P_I D_{1,I} P_I=0\).

For the bound, disjoint intervals commute. For maximal sizes \(l_1,l_2\), summing first over the intersecting interval costs at most the size of the other times its partner's unweighted norm. This gives \(2(l_1+l_2)|\Phi|_0|\Psi|_0\) for the unweighted commutator. The two generators have sizes at most 3 and bounded norms uniformly in small \(g\), since the gap is fixed. A chain of \(j\) commutators on one of the three inputs costs at most \(6^j(j+1)!\) times the input norm and generator norms. Its size is at most \(3(j+1)\). The two exponential series at radius \(r\) thus cost a geometric sum with terms proportional to
\[
 (j+1)\big[6e^{3k}(r|S_1|_0+r^2|S_2|_0)\big]^j.
\]
Choose the bracket below \(1/2\). The same absolute sum with its first three powers omitted is \(O(|\lambda|^3)\) at \(|\lambda|\le r/2\). This proves (7) even with individual commutator histories labeled by their supporting union. In particular small unions give the same terms on the line and the ring.

On a code input \(S_1 P=R_* V P\), \(P S_1=-P V R_*\). In the inner commutator \([S_1,H_0]\) the off-diagonal part of \(V\) appears with minus sign. Thus the projected first commutator contributes \(-2PVR_*VP\) and the nested one including its half contributes \(+PVR_*VP\). This works on each union separately. Distinct edges have zero code contribution because their pairs of charged cells differ. The field and section 2 account for all the other terms.

Let \(c(g)\) be the vacuum matrix element per edge of the projected second port coefficient, including its finite-\(g\) tail. Subtract \(M\lambda^2 c(g)\) by subtracting this scalar times the full identity on each edge. Write the rotated, subtracted Hamiltonian as
\[
 H'=H_0+\sum_I\Phi_I,\qquad
 C_{\rm cell}=b e_*+\lambda^2 c(g).
\]
The selected energies are the eigenvalues of \(H'\) plus \(M C_{\rm cell}\). Denote by \(f_I\) the local terms of \(H_f^{\rm spin}\) distributed as in section 2, with the two on-cell contributions from a bond allowed on its support. With \(f_I^P\) their embedding into the local vacuum block, the following bounds hold in \(|\cdot|_k\),
\[
\begin{aligned}
 |P\Phi P-W f^P|_k &\le C_k(\lambda^2 g^4+|\lambda|^3),\\
 |Q\Phi P|_k+|P\Phi Q|_k &\le C_k|\lambda|^3,\qquad
 |Q\Phi Q|_k \le C_k|\lambda|.                                               \tag{8}
\end{aligned}
\]
All projections here are on the indicated interval, even in the second line. The first inequality uses (2), with at most a factor two for scalar removal. Keeping the full \(Q\Phi Q\) term is essential. Its norm divided by \(W\) need not be small.

Take \(g>0,\ \lambda=g^4\) from now on, eventually fixed. In particular
\[
 \xi=g^2+|\lambda|/(g^2s_0)+|\lambda|\longrightarrow0.
\]
Constants can depend on every parameter in (1), including \(s_0\). The first error in (8) is \(O_k(W\xi)\), and \(\lambda^3/W\to0\). Using fourth order would improve powers. These two properties suffice.

## 5. Two elementary summation bounds [proved]

Here are details of the combinatorics used below. Supports \(X\) are finite connected sets in space or space and discrete time. An object \(\alpha\) may also carry labels integrated with a positive measure. It has a support \(X_\alpha\), size \(m_\alpha=|X_\alpha|\) and nonnegative majorant \(a_\alpha\). Write
\[
 D_k(a)=\sup_z\sum_{X_\alpha\ni z}e^{k m_\alpha} a_\alpha .
\]
For a family of \(j\) labeled objects use \(1/j!\) and sum over ordered lists. Suppose a link requires intersection, or intersection with one of at most \(d\) translates of the first support (including itself). Then the sum of the possible child activities \(a_\beta e^{(k+1)m_\beta}\) linked to \(\alpha\) is at most \(d m_\alpha D_{k+1}(a)\).

If \(dD_{k+1}(a)\le1\), the sum of all connected families containing a given site, with weight \(\prod a_\alpha\), and an extra \(e^{k\sum m_\alpha}\), is bounded by \(D_{k+1}(a)\). This remains true if connectivity is counted with multiplicity equal to the number of allowed spanning trees. To prove it, choose a root containing the site, overcounting by summing over choices. Deletion of that root splits a rooted tree into an unordered list of child trees. With root label held fixed, the sum of these trees is bounded recursively by
\[
 a_\alpha e^{k m_\alpha}
 \exp\bigg(\sum_{\beta\sim\alpha}{\rm tree}(\beta)\bigg)
 \le a_\alpha e^{(k+1)m_\alpha}.
\]
Induct on tree depth starting with the single root. The \(1/j!\) becomes \(1/(j-1)!\) on choosing the root, and distributing the remaining labels among unordered subtrees gives the exponential series. This proves the bound by increasing the depth. A common factor \(c\) per tree edge can be included by multiplying activities by \(c\) and dividing the sum by \(c\). A factor \(j\) for any marked member can be bounded by \(2^j\). We will take activities strictly inside these bounds. For two choices differing by \(O(\varepsilon)\) in the input norm, the output differs by \(O(\varepsilon)\) under the same type of strict smallness. Indeed telescope the product and majorize both choices as well as their difference divided by a constant times \(\varepsilon\) by a common activity. Take the constant large enough and allow the factor \(2^j\). This proof applies with summable positive integral weights, and with submultiplicative norms replacing the activities.

For the logarithm of a hard-core sum the same tree bound suffices. Work in a commutative algebra, here even Grassmann polynomials with coefficient one-norm. The sum over disjoint objects equals the ordered-list sum with pair factors \(1-1_{X_i\cap X_j\ne\varnothing}\). Expanding these factors and grouping graphs by components shows that its formal logarithm is the connected-graph sum. For a fixed list order all edges of its intersection graph distinctly. A connected subgraph has a unique greedy spanning tree, obtained by scanning its edges in increasing order and skipping cycles. For tree \(T\) the other permissible edges are exactly those larger than every edge on the path in \(T\) between their endpoints. This follows by the scan, since the endpoints must already be joined when the edge is skipped. Thus the subgraphs with tree \(T\) form an interval of subsets, and their alternating sum is zero or \((-1)^{j-1}\). The absolute value of the connected coefficient is at most the tree count. With strict smallness the logarithm expansion converges absolutely, and exponentiating gives the original sum by the power series identity (one can first multiply each activity by an indeterminate). No assumption about a gap for the logical fermions enters this argument.

## 6. One long time interval [proved]

Fix a small \(\tau>0\) independently of \(g\), and put
\[
 T_s=\tau/W,\qquad {\cal T}=\exp(-T_s H').
\]
Let \(P_x\) also stand for the identity transfer of the bits with vacuum auxiliary input and output. We will need a spatial expansion
\[
 {\cal T}=\sum_{\{I_1,\ldots,I_j\}\ {\rm disjoint}}
 \bigotimes_{a=1}^j D_{I_a}\ \bigotimes_{x\notin\cup I_a}P_x .                \tag{9}
\]
The empty collection is included. The analogous \(D_I^0\) use \(P\exp(-\tau H_f^{\rm spin})P\), understood as the vacuum embedding. For any fixed finite \(k\) there are constants such that for sufficiently small fixed \(\tau\), then sufficiently small \(g\),
\[
 |D^0|_k\le C_k\tau,\qquad
 |D-D^0|_k\le C_{k,\tau}
 \left(\tau\xi+|\lambda|+T_s|\lambda|^3+e^{-\delta T_s}\right)=o_g(1).
                                                                            \tag{10}
\]
The norm includes the excited matrix elements at both time boundaries. Terms on proper short intervals agree with their line constructions. Each \(D_I\) is Hermitian and conserves the total physical charge on \(I\).

### Expansion and time summation

At finite volume expand in \(\Phi\) about \(H_0\) by iterating the integral equation for the exponential. This gives \(j\) insertions \(-\Phi_I\) integrated in time order, or \(1/j!\) on the time cube with ordering imposed on the product. Convergence before any regrouping follows by comparison to \(\exp(T_s\sum_I\|\Phi_I\|)\). Resolve the legs at each insertion into products of \(P_x,Q_x\) on its support. A free segment preserves this label. A vacuum segment is \(P_x\), an excited segment has norm at most \(e^{-\delta s}\) for duration \(s\). The sum over local label assignments costs at most \(4^{|I|}\) per event. In (8) the appropriate local block bounds hold separately for each resolution. A site with no insertions contributes either \(P_x\) or a singleton \(Q_x e^{-T_s h_x}\) of norm at most \(e^{-\delta T_s}\).

Join successive events on the same cell if the intervening leg is excited. An excited segment to time 0 or \(T_s\) is a boundary leg. Any event with only vacuum labels is a singleton in this graph. Integrating its norm costs \(T_s\|P_I\Phi_I P_I\|\). It can be split into the reference \(W f_I^P\), of integrated norm \(O_k(\tau)\), and an error of integrated norm \(O_k(\tau\xi)\).

For a connected group of \(j\) events using excited legs keep the decay on a spanning tree of those legs and drop other decay factors except for a boundary leg if used. At fixed labels and times the successive legs are determined, so overcounting by trees requires only that supports meet along a tree edge. There is no independent choice of a matching between successive events. If the group has a boundary leg, root at an incident event. Its time integral with that decay is at most \(1/\delta\) at either end. Eliminate the leaves first. Each relative time integral is at most \(\int_{\mathbb R}e^{-\delta |t|}\,dt=2/\delta\). Dropping time restrictions gives, after summing both ends and possible roots, a bound by
\[
 2j\,\delta^{-1}(2/\delta)^{j-1}
 \prod_{i=1}^j \left(4^{|I_i|} C_{I_i}|\lambda|\right) ,
\]
per intersecting tree, where \(C_I\) majorizes the resolved blocks after removing the indicated power of \(\lambda\). Such \(C_I\) have uniformly bounded weighted norms by (8) at a larger exponent. Choosing the root by summing over events suffices because any boundary leg incident there has the same time factor for that end.

If there is no boundary leg, the earliest event has vacuum input on every cell in its interval. Any incoming excitation would connect it to an earlier event or to the boundary. It has excited output somewhere, so costs \(C_I|\lambda|^3\). With its unrestricted time integral we have the bound
\[
 j\,T_s (2/\delta)^{j-1}|\lambda|^{j+2}
 \prod_{i=1}^j4^{|I_i|}C_{I_i}.
\]
We did not need the extra suppression of the last event. In both estimates the time factor is bounded by an integral over the full cube, even if there are events from other groups interspersed. The \(1/j!\) for each group follows by the label partition count of section 5. More explicitly, for a fixed global list, local labels and times, the excited graph has only one component partition. Sum over candidate partitions, relax restrictions between groups, and use the product of these bounds. For \(l\) unordered groups of sizes \(j_1,\ldots,j_l\) the original factorial then gives \(1/(l!\prod_i j_i!)\) when sizes are summed as an ordered list.

Apply the tree estimate with \(d=1\), absorbing \(4^{|I|}\), the edge factor \(2/\delta\) and the marking factors into the weights. The two bounds on the groups are \(O_k(|\lambda|)\) and \(O_k(T_s|\lambda|^3)\), respectively. Here one may first bound \(j\le2^j\) and use event weights proportional to \(|\lambda| C_I\), multiplying the second total by \(T_s|\lambda|^2\). This shows why the extensive \(Q\Phi Q\) interaction never needs to be small in units \(W\).

### Spatial grouping

For the equality (9) group the original events by spatial overlap, including the untouched excited singletons separately. Disjoint spatial groups factor because time ordering on disjoint tensor factors commutes and the shuffles give unrestricted independent ordered integrals. A spatially connected group is a connected family, by spatial intersections, of the groups bounded above. The second application of section 5 therefore converges for \(\tau\) small followed by \(g\) small. The term with every event in the reference vacuum block gives \(D_I^0\) after the change of variable \(t\mapsto Wt\). Every difference term contains a marked nonreference group. The marked estimate gives (10).

Here are explicit sufficient inequalities for the two tree sums. Choose
\[
 C_I=\frac{\|Q_I\Phi_I Q_I\|}{|\lambda|}
     +\frac{\|Q_I\Phi_I P_I\|+\|P_I\Phi_I Q_I\|}{|\lambda|^3},\qquad
 c_\lambda=\sup_x\sum_{I\ni x} e^{(k+2)|I|}\,2\cdot4^{|I|} C_I|\lambda| .
\]
The norm (8) at exponent \(k+2+\log4\) gives \(c_\lambda=O_k(|\lambda|)\). If \((2/\delta)c_\lambda<1\), section 5 at exponent \(k+1\) bounds the reference and all nonreference groups respectively by
\[
 A_s=\tau |f^P|_{k+1},\qquad
 B_s=T_s |P\Phi P-W f^P|_{k+1}
 +e^{-\delta T_s}+(2/\delta+T_s|\lambda|^2)c_\lambda .
\]
Indeed the 2 inside \(c_\lambda\) absorbs \(j\le2^j\), the edge factor is \(2/\delta\), and the two prefactors left after this absorption are \(2/\delta\) and \(T_s|\lambda|^2\). Take \(A_s<1/4\) and \(B_s<1/4\), in that order. In the spatial sum weight every nonreference group additionally by \(1/(2B_s)\) if \(B_s>0\). The input is at most \(A_s+1/2<1\). Section 5 at exponent \(k\) now bounds \(|D^0|_k\le A_s\) and \(|D-D^0|_k\le2B_s\) since any difference has at least one such group. For \(B_s=0\) the latter bound is immediate. This proves (10) with no volume-dependent choice.

Time reflection of the cube and taking adjoints prove Hermiticity per spatial support. Free projections and the resolved events preserve the local physical charge, which proves the charge assertion. All histories live on their supporting union. When the union is short compared with the ring, all the interval commutators and integrations defining it lift uniquely to the line up to translation. This proves the locality assertion in (10).

## 7. Removing every auxiliary leg on a torus [proved]

Take \(N\) time steps, with \(M,N\) large finite integers of either parity. The trace is \({\rm Tr}\,{\cal T}^N\) in one selected translate. The following construction is needed because a single bit operator on an excited history need not have even fermion parity.

### Vertices and parity

Use a charge eigenbasis of the auxiliary label independent of the bits. In the \(W\) sector use the clock eigenvectors, with vacuum label 0. In the other sectors use position and head type. The physical charge is \(2N_{\rm bits}+q_{\rm aux}\). Expand (9) on each row and fix the auxiliary labels on the vertical links, identifying the last outputs with the first inputs. Each chosen interval is a vertex, called a tile below. Unused sites transmit bits unchanged with auxiliary label 0. Each nonzero auxiliary link must join two tiles.

At a tile the bit matrix \(D_I(\alpha',\alpha)\) has a fixed integer bit difference
\[
 d_I=(q_{\rm aux}(\alpha)-q_{\rm aux}(\alpha'))/2 .
\]
If this is not integral the matrix vanishes. Connect tiles by all nonzero links. Every connected component has \(\sum d_I=0\), since all nonzero labels cancel internally. This holds also when it winds in space or time.

On each nonzero link choose a bit \(\rho_e\) such that the incident sum at every tile is \(d_I\bmod 2\). All other links have \(\rho_e=0\). Solutions exist on each component. Set non-tree values to zero and solve from the leaves of a spanning tree. The root equation holds by the even sum. Use the arithmetic average over solutions, separately per component. This inserts one in the trace and respects translations and time reflection.

Temporarily append one dummy mode after the \(n\) modes at each site. At the tile take the matrix unit on the dummy occupations specified by the incoming and outgoing \(\rho\)'s together with the bit matrix, in the ordinary site occupation basis. On unused sites transmit the bits and project the dummy to zero. These augmented matrices have even parity on each tile, by the equation for \(\rho\). Their ordinary spin trace product equals the bit trace of the history, since each dummy occupation is fixed on each link. Neither an independent physical mode nor a degeneracy has been added.

### The two seams

Use increasing cell order starting at a fixed spatial cut, and increasing mode order in each cell. In fixed total augmented parity \(p=\pm1\) any even interval matrix is the CAR matrix in its local cyclic order with spatial seam sign \(\sigma=-p\). For an interval away from the cut, spectator signs cancel by evenness. For a crossing interval move the tail of the ring, from the start of this interval, to the front. On an occupation state of total number \(m\), with \(r\) particles in the moved part, the Fock permutation has sign
\[
 (-1)^{r(m-r)}=(-p)^r .
\]
The bra and ket signs together twist all legs in that part by \(-p\). By evenness one can instead twist the other part. There is at most one crossing tile on a row. For a tile covering the entire circle one can fix the order starting at the cut, or average the equivalent ordered representations in the projected trace. All such terms will be exponentially small in the action norm. The same spatial sign is used on the dummy modes. This derivation uses conservation of the augmented parity for each history. The microscopic bit parity alone need not be conserved during an excursion.

Here are explicit conventions for the Grassmann contraction. For vertical link \(r\) from row \(r\) to row \(r+1\) use \(\bar\psi_{x,r,i},\psi_{x,r,i}\), and similarly for the temporary dummy. A gate at row \(r\) uses output \(\bar\psi_r\) and input \(\psi_{r-1}\). For an ordered matrix unit \(|A\rangle\langle B|\) its kernel is the product of output bars in increasing order in \(A\), followed by input variables in decreasing order in \(B\). The identity kernel on a set is
\[
 I_{I,r}=\exp\left(\sum_{x\in I,i}\bar\psi_{x,r,i}\psi_{x,r-1,i}\right).
\]
We apply \(\sigma\) to spatially continued variables, and a sign \(\theta=\pm1\) to inputs continued from time \(-1\) to \(N-1\). Define \({\cal L}\) on disjoint variable pairs by the product rule with
\[
 {\cal L}(1)={\cal L}(\psi\bar\psi)=1,\qquad
 {\cal L}(\psi)={\cal L}(\bar\psi)=0,
\]
reordering anticommuting variables before the rule. In particular \({\cal L}(\bar\psi\psi)=-1\). This convention includes the on-link Gaussian measure.

For a product of even kernels, contraction with \(\theta=-1\) gives the ordinary trace, and \(\theta=+1\) inserts total parity. Indeed place consecutive rows in descending time order. At an interior link input variables in reverse order followed by bars in forward order give one if occupations coincide, zero otherwise. The closing link in the order bars then reversed inputs gives \((-1)^{|A|}\) for the closing state \(A\), times \(\theta^{|A|}\). Products of disjoint even kernels give the kernel of the corresponding graded tensor product. This follows by moving the first inputs past the next outputs and then past the next inputs, with sign one for a whole even second kernel. Equivalently, permute whole blocks to the chosen cyclic order, with the bra and ket permutation signs already obtained above.

Define \(Z_{\sigma,\theta}\) to be the contraction summed over histories after the stated decorations, with no parity projection yet. The spin partition function is
\[
 {\rm Tr}\,{\cal T}^N
 =\frac12\sum_{p=\pm1}\big(Z_{-p,-1}+p Z_{-p,+1}\big).                       \tag{11}
\]
This is projection by \((1+p(-1)^{\cal N})/2\) in the spatial sector \(-p\). It applies even when \(M\) is odd. Individual terms need not be positive. In particular division by a periodic free determinant would be invalid at some sizes.

### A sum of disjoint components

Factor out the global data identity \(\prod_{x,r} I_{\{x\},r}\) in each contraction. At each tile multiply the augmented kernel by \(I_{I,r}^{-1}\) for the data. Unused dummy sites contribute one. Contract the dummy Grassmann variables. Every dummy occupation 1 occurs at both ends of its link, and only inside one component. Before this contraction the tile kernels are even, so components can be moved next to themselves without a sign. Within a component perform the contraction in the full exterior algebra, retaining its signs. The result is a polynomial \(a_{\cal C}\) in data variables alone, with equal numbers of bars and inputs by \(\sum d_I=0\). Sum the auxiliary labels and average the solutions for \(\rho\) for this component. A single tile with only zero links is allowed. Two components are compatible exactly when their tile sites in space and row are disjoint. In particular, adjacency across a vacuum link imposes no exclusion. All exposed links carry 0. We have obtained
\[
 Z_{\sigma,\theta}={\cal L}_{\rm data}\left[
 \exp\Big(\sum_{x,r,i}\bar\psi_{x,r,i}\psi_{x,r-1,i}\Big)
 \sum_{\text{disjoint components}}\prod_{\cal C}a_{\cal C}\right].         \tag{12}
\]
The temporal continuation in the exponential and both continuations in the component kernels are understood. Components with nontrivial winding have been included.

The construction is local on the plane. To verify the continuation rule on a small component crossing a cut, lift all its coordinates to one chart. Changing the lift of a whole augmented tile by a period multiplies each of its legs by the same seam sign and hence its kernel by one. At a cut through a tile the partial continuation is the spatial sign derived above. On a link crossing the time cut the input continuation provides the temporal sign. In chart coordinates the two ends of each occupied dummy link now coincide, so their factors cancel in contraction. More explicitly, assign to row \(r\) of a lifted tile the period index of its output, and at each site its lifted spatial period index. The input index in time differs by one from the output index only at row zero. Redistributing signs by the common row index leaves every even tile unchanged, and the two indices for the same dummy link are then equal. The surviving data factors are exactly those obtained by continuing the plane polynomial. This argument does not require the individual data monomials on a tile to be even.

## 8. The action norm and the free transfer [proved]

Give each variable the gate location where it is used, so that \(\bar\psi_{x,r,i}\) and \(\psi_{x,r-1,i}\) both belong to \((x,r)\). A polynomial supported on a connected set \(A\) of gates has norm \(|K_A|_1\) equal to the sum of absolute coefficients of ordered monomials, including the constant. Set
\[
 \|K\|_\mu=\sup_z\sum_{A\ni z}e^{\mu|A|}|K_A|_1.                            \tag{13}
\]
Connectivity is by nearest neighbors in space or time. Keep a support label on constants. The exterior coefficient norm is submultiplicative since each monomial product is zero or a signed monomial.

For a tile of length \(l\) the coefficient sum after resolving auxiliary labels and removing the bit identity is bounded by \(B_n^l\|D_I\|\), for example
\[
 B_n=(5b)^2 2^{3n+2}.
\]
There are at most \((5b)^{2l}\) label pairs and \(2^{2nl}\) bit matrix elements per pair. The inverse identity costs \(2^{nl}\). Averaging over decorations costs at most the maximum bound, and dummy contraction has coefficient norm at most one as a map. Even after relaxing matching constraints, a fixed set of tile labels determines the excited links if feasible. No sum over independent graphs of such links is needed.

For specificity take (10) at \(k=20+\log B_n\). The component graph uses spatial tile overlap between neighboring rows, so section 5 applies with \(d\le 3\). To see both convergence and smallness at once, write every tile as \(D^0_I+(D_I-D^0_I)\), with the first term zero on excited legs. Give the second term an extra weight \(s=1/(24|D-D^0|_k)\) if the denominator is nonzero. Take \(\tau\) small enough that \(|D^0|_k<1/24\), then \(g\) small enough that \(s>1\). If the difference vanishes, only the reference calculation is needed. The weighted input at exponent 15 after the factor \(B_n^l\) is at most \(1/12\). The component sum at exponent 14 is then at most \(1/12\), and the connected hard-core logarithm at exponent 10, with \(d=1\), is also bounded by \(1/12\). These are sums of absolute majorants, using the tree bound for the alternating coefficient of each fixed list in the logarithm. Every difference in the logarithm contains a difference tile. Removing the extra weight bounds it by \(1/(12s)=2|D-D^0|_k\). Since \(T_s|\lambda|^3=\tau g^2/s_0\), (10) gives \(O(g^2)\) for fixed \(\tau\) and fixed band parameters.

We obtain an absolutely convergent exponent in (12), including every scalar term. The plane version is translation invariant in space and row. It is neutral and invariant under the antilinear order-reversing involution
\[
 (\bar\psi_{x,r,i})^*=\psi_{x,-r-1,i},\qquad
 (\psi_{x,r-1,i})^*=\bar\psi_{x,-r,i}.                                       \tag{14}
\]
Indeed this interchanges tile inputs and outputs at the reflected gate. Use Hermiticity in (9), reversal of the auxiliary links, the same averaging of decorations and invariance of the pair contraction. The identity division and logarithm preserve this property. Spatial reflection and time reversal of the physical Hamiltonian are not needed.

The reference exponent is the free kernel with one-particle transfer \(e^{-\tau h}\). To prove this on the line, first use any finite open interval with terms supported inside it. All reference tiles have vacuum legs and are individually even. Fermionization preserves products there, and the sum on a row is the kernel of the exponential of the number-conserving quadratic form. On the \(m\)-particle space this exponential is the \(m\)-th exterior power of the one-particle transfer, by differentiating the exterior power. Its matrix elements are minors, which are the coefficients of \(\exp(\bar\psi_r e^{-\tau h}\psi_{r-1})\) with the input order reversed. The scalar is one. Dividing by the identity and taking the logarithm gives only the difference of the two bilinears. The logarithm agrees with the convergent one by expansion at \(\tau=0\). One may label the individual reference terms with formal parameters first. Equality of coefficients then identifies the connected support of every product of terms, including when an on-cell contribution was assigned to an edge. The free series has exponential support bounds at any fixed exponent since its \(j\)-th matrix power is a sum of paths of at most \(j\) steps with bounded row sum to the \(j\)-th power and factorial denominator \(j!\). Open intervals therefore exhaust the plane calculation. For the full free exponent use the twisted periodization of the full path sum, equivalently \(e^{-\tau h_\sigma}\) on the ring, with the convention \(c_{x+M}=\sigma c_x\).

Let \(d_*=\min(M,N)\). For the infinite-volume difference of the interacting and reference logarithms write \(K=\{K_A\}\). Use \({\cal P}_{\sigma,\theta} K\) for the sum of translates on the torus of the terms with \(|A|< d_*/4\), continuing the variables with the two signs. Use one representative per translation orbit on the plane and all translates on the torus. Every such connected union lifts uniquely up to a common period, including every interval, overlap, link and log graph in its construction. This follows since a noncontractible path needs at least \(d_*\) steps and the coordinate diameters in a chart are at most \(|A|-1\). Terms on larger sets in the torus log are bounded in norm at exponent 1 by \(C e^{-9d_*/4}\) from the norm at 10. The free path sum has the same type of tail by the factorial estimate, labeling a wrapped path by its visited support including any assigned edges. A bound per site on periodization follows by rooting at a visited lift of that site, overcounting if necessary. These estimates also cover any ambiguity in ordering full-circle tiles.

In particular the following representation holds as an equality for all sufficiently large finite \(M,N\),
\[
\begin{split}
 Z_{\sigma,\theta}
 &= {\cal L}_{\rm data}\exp\left[
    \sum_{r=0}^{N-1}\bar\psi_r e^{-\tau h_\sigma}\psi_{r-1}
       +{\cal P}_{\sigma,\theta}K+R^{\sigma,\theta}_{M,N}\right],\\
 &\|K\|_1=O(g^2),\qquad
 \|R^{\sigma,\theta}_{M,N}\|_1\le C e^{-d_*}.                                \tag{15}
\end{split}
\]
In the last line \(\|\cdot\|_1\) denotes (13) with exponent 1. The remainders are neutral. They include the difference between the actual free history convention on winding supports and the twisted free path sum. Winding is retained in the equality. No relative estimate on a nearly vanishing fermion determinant has been used. P below explicitly allows the errors in (15).

This is an exact reduction to a weakly interacting lattice fermion problem in discrete imaginary time. Its interaction can couple different rows. It does not assert the existence of a quasi-local, instantaneous, data-only Hamiltonian with the same spectrum.

## 9. The one infrared input P [assumed]

Here is a fermion-only version. The positivity restriction can be used if desired and is included in P. It concerns only the combined partition function. In particular P need not apply to arbitrary complex Euclidean weights.

Take \(n\) lattice orbitals, with a Hermitian nearest-neighbor symbol \(h(k)\) as a trigonometric polynomial of degree at most one. Suppose \(h(0)<0,\ h(\pi)>0\), with \(2n\) simple determinant roots \(k_a\) in \((-\pi,\pi)\), \(n\) on either side of zero. Let \(s_a\) be the sign of the crossing slope, positive on the positive roots, negative on the negative roots. Write \(v_a^0>0\) for the absolute eigenvalue slopes, with repetitions allowed. Require positive circular distances
\[
 \delta_2=\min_{a\ne b}\|k_a-k_b\|_{2\pi},\qquad
 \delta_4=\min_{\{a,b\}\ne\{c,d\}}\|k_a+k_b-k_c-k_d\|_{2\pi} .
\]
The pairs are unordered multisets, and \(\|y\|_{2\pi}=\min_{m\in\mathbb Z}|y-2\pi m|\). Define \(J={\rm diag}(s_a)\) and the lattice
\[
 \Lambda=\{z\in\mathbb Z^{2n}:\textstyle\sum_a z_a\in2\mathbb Z\}
 \ \cup\
 \{z\in(\mathbb Z+1/2)^{2n}:\textstyle\sum_a z_a\in2\mathbb Z+1\}.             \tag{16}
\]

For every such fixed \(h\) and all sufficiently small fixed \(\tau>0\), suppose there exists \(\varepsilon(h,\tau)>0\) with the following property. Use the lattice Grassmann integrals (15) with \({\cal L}\) and the two continuations in section 7, and form \(Z\) by the right hand side of (11). The plane interaction is translation invariant, even, neutral, invariant under (14), with \(\|K\|_1<\varepsilon(h,\tau)\) in (13). The neutral finite-torus changes have the bound in (15) with some finite \(C\) independent of the two sizes. For each sufficiently large \(M\), suppose \(Z(M,N)\) for all sufficiently large \(N\) is a sum of positive real numbers raised to the \(N\)-th power, a finite list independent of \(N\), with repetitions allowed. No hypothesis is made about gaps of that list. No individual sign-sector determinant is required to be invertible.

The assertion of P is existence of a real \(e_f\), real \(k_a^*\) and a real symmetric positive matrix \(V_G\) with
\[
 \max_a|k_a^*-k_a|+\|V_G-{\rm diag}(v_a^0)\|\longrightarrow0
 \quad\text{as }\|K\|_1\longrightarrow0 ,
\]
taking the free values at zero. Put \(\chi_a=s_a k_a^*/(2\pi)\), and let \(u_j\) be the \(2n\) absolute eigenvalues of \(V_G^{1/2}J V_G^{1/2}\). For \(t=N\tau/M\) in any compact subinterval of \((0,\infty)\) the assertion is
\[
\begin{aligned}
 e^{N\tau M e_f} Z(M,N)&={\cal B}(t,M\chi)+o(1),\\
 {\cal B}(t,y)
 &=\exp\!\left(\frac{2\pi t}{24}\sum_j u_j\right)
 \prod_{j=1}^{2n}\prod_{l\ge1}(1-e^{-2\pi t l u_j})^{-1}
 \sum_{z\in\Lambda}\exp[-\pi t(z-y)^t V_G(z-y)] .                            \tag{17}
\end{aligned}
\]
Here superscript \(t\) on a vector denotes transpose. The error is absolute after bulk normalization. All parameters are independent of \(M,N\), and no boundary chemical potential or adjustable band counterterm is permitted in the input. The dressed angles in P are parameters of the zero-mode offsets. Identifying singularities of microscopic Green functions at these angles would require additional information. This is one universality conjecture for weak lattice fermions. It asks for a torus heat trace at finite aspect ratio. It does not assume the microscopic spectrum, a matching transformation, convergence of eigenvectors or any operator correspondence.

### Verification of the hypotheses [proved]

Use (1) and section 3, then fix \(\tau\) satisfying both the smallness conditions of P and those of sections 6 and 8. All constants are finite at these fixed parameters. Choose \(g>0\) sufficiently small, \(\lambda=g^4\), so \(5B_p<\gamma\) and (15) is below the threshold of P. Section 8 proves the symmetry and the bounds, including those for finite tori. By (11) the positive list in the hypothesis is \(\exp(-\tau E'_j/W)\) for all the eigenvalues \(E'_j\) of \(H'\) in a single translate. Both the number of terms and all entries are independent of \(N\). The heat trace condition therefore holds before making an infrared inference. In particular there is no smallness threshold being evaluated on a free Hamiltonian whose velocity tends to zero with \(g\). The free symbol in (15) is fixed.

## 10. Free normalization and the obstruction on rings [proved]

We check the full formula at the free point with zero torus changes. This also gives a counterexample to a version of P omitting the zero modes.

The spatial mesh is \(k=2\pi(m+\alpha)/M\), with \(\alpha=1/2\) at even particle number, \(\alpha=0\) at odd particle number by (11). Put \(x_a=M k_a/(2\pi)\). The last mesh index to the left of a chosen filled edge is denoted by \(m_a\). At a negative-slope edge this is the last empty index before occupation starts. At a positive-slope edge it is the last occupied index before occupation ends. The midpoint is \(c_a=m_a+\alpha+1/2\) in mesh units. The filled reference for these edges has
\[
 {\cal N}=\sum_a s_a m_a=\sum_a s_a c_a .
\]
Indeed the occupation count along the mesh begins and ends at zero, with changes \(-s_a\) just after the indicated indices. Summation of intervals, or summation by parts of this step function, gives the formula. For a shift of finitely many levels use the same crossing band in each small edge neighborhood. Thus \(z_a=s_a c_a\) takes exactly the values (16) as the parity choice varies, locally around the filled seas. The offset \(s_a(c_a-x_a)\) is the excess particle number at that edge relative to the continuum count. Particle-hole excitations at fixed count do not change the parity.

For the ground energy of such a sea take the sum of occupied one-body eigenvalues. It is smooth away from the crossings, even if occupied bands coincide, since the trace on a separated spectral subspace is smooth (use the finite resolvent contour around that subspace). Near each crossing separate its simple eigenvalue \(\epsilon_a(k)\) by a smooth cutoff equal to one nearby. The smooth periodic remainder has mesh error \(O(M^{-2})\) or smaller in the unnormalized sum, by integrating its Fourier coefficients by parts at least three times and summing the multiples of \(M\). Let \(\Delta=2\pi/M\). For a smooth cut-off branch \(f\) summed on the left through a last midpoint boundary \(k_c=\Delta c_a\), the midpoint formula is
\[
 \sum_{k<k_c} f(k)
 =\Delta^{-1}\int^{k_c} f(k)\,dk-\Delta f'(k_c)/24+O(\Delta^2).
\]
Integrate the Taylor series on each length-\(\Delta\) cell centered at a mesh point. The quadratic term gives \(\Delta^3 f''/24\), and summing the next-order bound then dividing by \(\Delta\) costs \(O(\Delta^2)\). Summing on the right reverses the boundary sign. Since \(f(k_a)=0\), \(f'(k_a)=s_a v_a^0\), displacement of the upper or lower limit from \(k_a\) contributes \(+\Delta v_a^0(c_a-x_a)^2/2\). This holds uniformly for bounded displacements, including exact mesh zeros. We obtain
\[
 E_{\rm sea}=M e_f^{(0)}
 +\frac{2\pi}{M}\sum_a v_a^0\left[\frac{(z_a-s_ax_a)^2}{2}-\frac1{24}\right]
 +O(M^{-2}),\qquad
 e_f^{(0)}=\int_{-\pi}^{\pi}\frac{dk}{2\pi}\,{\rm tr}\min(h(k),0).           \tag{18}
\]

At fixed excess number the occupied levels at one edge, ordered starting with the highest occupied one in increasing-energy coordinates, differ from the consecutive sea by displacements \(d_1\ge d_2\ge\cdots\ge0\) of finite sum. Strict Pauli ordering gives these inequalities, and conversely every fixed partition gives allowed levels for large \(M\). Its added energy is \(\Delta v_a^0\sum_i d_i+O(\Delta^2)\) for fixed partition. The generating function is \(\prod_{l\ge1}(1-e^{-2\pi t v_a^0 l})^{-1}\) by counting parts of each size.

For passage to the heat trace use the unrestricted filled negative sea on each mesh as a bound, before projection. Its centered energy in (18) is bounded in units \(1/M\). Each flipped occupation at distance \(r\ge2\) mesh spacings from a crossing within a fixed patch costs at least \(c r/M\) for some \(c>0\) by simplicity, with boundedly many levels per unit interval of \(r\). Off the patches all flips cost at least a fixed positive amount. At \(t\ge t_0>0\) the product of flip sums is bounded by a constant times \(\prod_{r\ge2}(1+e^{-c' t_0 r})^{C_n}\), with a tail tending to one, and the off-patch factor tends to one as \((1+e^{-c''t_0 M})^{nM}\). Levels within two spacings give only a bounded factor. Truncation to finitely many flips in fixed patches followed by removal of the cutoff proves (17) at zero interaction. The possible near-zero levels cause no loss of uniformity. For instance \(h(k)=1-2\cos k\) has \(k_\pm=\pm\pi/3\) and distinct unordered pair sums. On \(M=6l\), \(M\chi=(l,l)\in\Lambda\). On \(M=6l+1\) the residual vector is \((1/6,1/6)\) modulo the lattice. Both lengths have the same oscillator Casimir term but different total \(1/M\) terms.

## 11. Spectrum and central charge [conditional on P]

We now use P once, in (17). All subsequent implications are elementary. Define the dimensionless centered levels
\[
 X_{M,j}=\frac{M}{2\pi}\left(E'_j/W-M e_f\right).
\]
For every \(t>0\) choose integers \(N\) with \(t_M=N\tau/M\to t\). By (11), (15) and (17),
\(\sum_j e^{-2\pi t_M X_{M,j}}={\cal B}(t_M,M\chi)+o(1)\).
The quadratic form is positive definite, so the theta sum is continuous and bounded above and away from zero on compact aspect intervals and the compact torus of offsets \(\mathbb R^{2n}/\Lambda\). The same is true of the oscillator factor.

Here are details of recovering levels without interchanging a zero temperature limit and a volume limit. A fixed aspect gives a uniform lower bound on every \(X_{M,j}\) by positivity of the trace. It also bounds the count below every fixed upper cutoff. Extract a subsequence with \(M\chi\to y\bmod\Lambda\) and, by successive extraction, with every ordered \(X_{M,j}\) converging in the extended interval up to \(+\infty\). For any \(t>0\), the tail from \(X_{M,j}>B>0\) is bounded by \(e^{-2\pi(t_M-t'_M)B}\) times the trace at a mesh aspect \(t'_M\to t/2\), hence tends uniformly to zero as \(B\to\infty\). The limiting multiset has Laplace sum \({\cal B}(t,y)\) for all \(t>0\). This determines it uniquely. The smallest exponent follows by taking the large-\(t\) logarithmic slope and its multiplicity by removing that exponential and taking the limit. Subtract and iterate. Finiteness at each positive \(t\) and local finiteness justify these limits by domination. Expanding the right hand side of (17) therefore gives the multiset
\[
 {\cal E}(y)=
 \left\{-\frac{\sum_j u_j}{24}+
 \frac12(z-y)^t V_G(z-y)+\sum_{j,l\ge1} u_j l\,m_{jl}
 \ :\ z\in\Lambda,\quad m_{jl}=0,1,\ldots\right\},                            \tag{19}
\]
where \(1\le j\le2n\) and only finitely many occupations are nonzero. Every fixed ordered member varies continuously with \(y\bmod\Lambda\), since locally only a finite number of terms can lie below a fixed cutoff. The subsequence argument proves that for every fixed rank \(j\), \(X_{M,j}={\cal E}_j(M\chi)+o(1)\) along all sizes. This includes arbitrary near degeneracies.

Put \(e_0=(C_{\rm cell}+W e_f)/b\), \(U_j=b W u_j\) in physical site units, and define
\[
 D_V(y)=\min_{z\in\Lambda}(z-y)^t V_G(z-y).
\]
The exact sector gap of section 1 puts every fixed rank of the low spectrum in the selected translates for sufficiently large \(M\). The formula for one translate is \(e_0 L+(2\pi bW/L){\cal E}_j(M\chi)+o(L^{-1})\). Take \(b\) copies with multiplicities. In particular
\[
 \boxed{\displaystyle
 E_L=e_0 L-\frac{\pi}{12L}\sum_{j=1}^{2n} U_j
              +\frac{\pi b W}{L}D_V(M\chi)+o(L^{-1}),\qquad L=bM .}             \tag{20}
\]
The bulk density equals the exact selected density in section 1 by taking the limit. A velocity measured in cells per logical time must be multiplied by \(bW\), since the cell momentum equals \(b\) times the site momentum and the band energy is in units \(W\). Pairing any \(n\) right and \(n\) left speeds and taking their arithmetic means \(v_a\) gives \(\sum_j U_j/12=\sum_a v_a/6\). There need not be a common speed.

### Why there is no single vacuum coefficient on all compatible lengths

The set (16) is a lattice. The integer part is the even-sum lattice of covolume two and the other coset is its translate by a half-vector of odd sum, whose double lies in the even-sum lattice. For every \(\chi\) there are \(M_l\to\infty\) with \(M_l\chi\to0\bmod\Lambda\). Subdivide a compact fundamental parallelepiped into successively smaller boxes and take differences of two multiples in the same box. If the differences stay bounded along a subsequence there is an exact period and one can take its multiples. Then \((M_l+1)\chi\to\chi\bmod\Lambda\). At sufficiently small coupling all \(0<\chi_a<1/2\) by the branch signs and continuity in P. Consequently \(\chi\notin\Lambda\) and \(D_V(\chi)>0\). The two subsequences give distinct coefficients. This proves the failure of the all-compatible-size T1 formula within this weak phase under P. The same argument is unconditional at the free reference. It does not rule out other microscopic regimes by a no-go theorem.

### What the spectral count means

Subtract the zero-mode energy in (20), or take the recurrent subsequence. The oscillator Casimir contribution is \(-2\pi/24\) times each of \(2n\) independent chiral speeds in the coefficient of \(1/L\). Equation (19) supplies the independent oscillator spacings. In the usual convention \(c_L=c_R=n\), this is \(c_{\rm eff}=n\) in the sense of a velocity-resolved Gaussian spectrum. A single scalar energy coefficient without independently known velocities would only determine a weighted sum.

More explicitly, \(J\) has signature \((n,n)\). If \(O\) is orthogonal with \(O^t V_G^{1/2}J V_G^{1/2} O=J\,{\rm diag}(u_j)\) in chirality order, put \(S=V_G^{-1/2}O\,{\rm diag}(\sqrt{u_j})\). Then \(S^t V_G S={\rm diag}(u_j)\) and \(S^t J S=J\) by taking the inverse of the diagonalized matrix. Inertia gives \(n\) speeds of each sign. The zero modes in normal coordinates are \(S^{-1}(z-y)\).

For the Lorentzian form \(J\), \(\Lambda\) is even and self-dual. On integer vectors the squared form is even by the sum parity. On half-integers write \(z_i=m_i+1/2\). Each \(m_i(m_i+1)\) is even and the signed \(1/4\)'s cancel. Polarization and closure imply integrality of the pairing. The covolume is one by the two cosets, hence the dual is the same lattice since \(|\det J|=1\). This continues to hold for \(S^{-1}\Lambda\). At \(y=0\), (19) has the compact Gaussian zero modes on this lattice and the oscillator partitions of \(n\) right and \(n\) left currents. At other offsets it is the corresponding shifted spectrum. For a normalization check, a chiral current with modes \([a_m,a_l]=m\delta_{m+l,0}\) gives \(L_m=\frac12\sum_l :a_{m-l}a_l:\). The commutator with \(a_l\) is \(-l a_{m+l}\) by the two contractions. The double contraction on the charge-zero vacuum for \(m>0\) gives \(\frac12\sum_{r=1}^{m-1}r(m-r)=(m^3-m)/12\), one unit of chiral central charge. \(L_0\) is the charge square over two plus the oscillator energy in units of the speed. Thus the spectral comparison has the stated normalization.

P alone gives no convergence theorem for local stress tensors, state-operator correspondence, or operator products. Different chiral speeds generally preclude identifying the physical Hamiltonian with one common-velocity cylinder generator. The \(b\) sectors are degenerate translates, with no \(b\)-fold multiplication of the central charge. Incompatible lengths and a full microscopic unitary Virasoro limit remain open.

## 12. What infrared control is still needed

### Resonance arithmetic [proved]

For a dressed displacement \(r=\max_a\|k^*_a-k_a\|_{2\pi}\) the new margins are at least \(\delta_2-2r,\delta_4-4r\) by the triangle inequality. In particular \(r<\min(\delta_2,\delta_4)/16\) suffices. The same budget works on running centers if the RG uses moving patches. Given these dressed gaps, a neutral process with two or four external legs within \(p\) of their centers cannot connect unequal singletons or unequal pair multisets respectively once \(2p<\delta_2-2r,\ 4p<\delta_4-4r\). This is exact cell translation momentum conservation modulo \(2\pi\), independent of the perturbation order that generated the external kernel. In site units divide the angles by \(b\), with reciprocal period \(2\pi/b\). Before reaching these cutoffs the oscillatory couplings must be estimated, including contributions to the self-energy and the forward matrix. The margins give no bound on \(r\). P supplies continuity for the limiting centers. Proving P by running-center RG would require controlling recentering throughout the flow, or an equivalent fixed-center argument with counterterms fixed by the original microscopic parameters.

### The forward terms [proved]

The readout itself generates an attractive density term. For a fixed bit word the isolated clock perturbation is \(h_L\sum n_i D_i\), \(D_i(j)=1_{j>i}\) diagonal. Solving for the first correction to the normalized vector gives \(-h_L\sum_i n_i (H_v-e_v)^+ D_i v\), where the plus denotes the inverse on \(v^\perp\), zero on \(v\). Projection of the next equation on \(v\) gives the energy correction \(-h_L^2\sum_{i,j} C_{ij} n_i n_j\), with \(C_{ij}=\langle D_i v,(H_v-e_v)^+D_j v\rangle\). To check its sign put \(\pi_j=v_j^2,\ P_j^{c}=\sum_{l\le j}\pi_l\). Substituting vectors \(v_j f_j\) into the quadratic form and using the equation for \(v\) gives \(\sum_{j<n}q v_j v_{j+1}|f_j-f_{j+1}|^2\). Summing the Poisson equation over sites through \(j\) gives the current
\[
 I_i(j)=\sum_{l\le j}\pi_l(1_{l>i}-\gamma_i)
       =-P_{\min(i,j)}^{c}(1-P_{\max(i,j)}^{c}) .
\]
The inverse form is \(\sum_{j<n}I_i(j) I_k(j)/(q v_j v_{j+1})>0\). Thus the distinct-pair coefficient is \(-2h_L^2 C_{ik}\). This is one contribution, not a sign theorem for the full interacting forward matrix. It is included by (9).

For chiral bosons normalized with unit fermion dimension \(1/2\) at the free point, a neutral integer transfer vector \(\ell\) has \(\sum_a\ell_a=0\). The Gaussian dimension in normal coordinates is
\[
 x(\ell)=\tfrac12\ell^t G\ell,\qquad
 G=S S^t=V_G^{-1/2}|V_G^{1/2}J V_G^{1/2}|V_G^{-1/2}.
\]
Indeed the integer transfer couples to \(\ell^t\phi\) and \(\phi=S\widetilde\phi\). The normal current fields give half the squared coefficient norm by their logarithmic covariance, equivalently by the zero-mode squares with the appropriate \(J\) converting charges to vertex labels. Conjugating \(G\) by \(J\) if using charge instead of vertex indices leaves the same norm bound. At diagonal free velocity \(G=I\). Positivity and continuity of finite matrix square roots imply \(\|G-I\|<1/6\) for sufficiently small changes, at each fixed \(h\). Then squared norm at least six gives dimension \(>5/2\). A neutral integer vector has even squared norm because \(m^2=m\bmod2\). Squared norms two and four correspond to transfers of one and two fermions, respectively, after canceling common indices. The zero vector allows current terms and current products, including marginal forward scattering. This argument concerns action vertices generated from the neutral fermion polynomials. The half-integral coset in (16) labels states of the spin trace and supplies no extra half-charge vertex in the action.

### What the arithmetic cannot prove [heuristic]

Near a weak Gaussian fixed point in one space and one time dimension, a fermion leg has engineering dimension \(1/2\). Time differences in the retarded kernels have all finite moments by (13). Localizing the two- and four-leg kernels would leave branch densities, derivatives of bilinears and forward current products below the oscillatory cutoff. Higher-degree resonances can exist. Their irrelevance at a nearby Gaussian fixed point does not prove that the flow reaches one. In particular distinct pair sums do not bound marginal beta functions, fix the interacting Fermi momenta, or control the normalization of the torus partition function. One needs estimates through the finite mismatch scales, summability or cancellations of the marginal flow afterwards, and the zero-mode and oscillator trace at scales comparable to the inverse circumference. P includes these last spectral consequences. No claim about absence of every higher-order resonance is used.

### The limitation of the instantaneous Hamiltonian estimate [proved]

The inverse in section 4 is local and never divides by differences of excited energies. Iterating at any fixed order is possible with enlarged supports, but (7) gives no common positive radius for unbounded order. An error \(O(M|\lambda|^r)\) on energies for fixed \(r\) cannot be substituted for \(o(1/M)\) at fixed \(\lambda\). A global band contour has a different problem. The free many-body bandwidth is the sum of the absolute one-particle energies, of order \(MW\) by a Riemann sum, since \(h\) is nonzero on open sets. Already in a decoupled tensor product with a spectator costing \(\delta\), the interval from the lowest to the highest vacuum-band energy contains excited-sector levels for \(MW\) large enough. The example itself admits exact decoupling. It shows why there is no volume-independent separated low cluster argument based on the on-site gap alone. It does not show that every possible exact Hamiltonian transformation fails for the present bond. Equations (9) through (15) avoid that question. Projecting the remainder of (7) to the code by hand would miss the internal excited histories and the winding terms.

## 13. Relation to constructive RG [heuristic]

This is an offline comparison. No item in this section is an input to the derivation. I have marked the references for checking, including where the exact scope of a theorem would matter. I do not know a published result establishing P. That is a statement about what I can identify, not a negative result about the literature.

* Benfatto and Mastropietro, "Universality Relations in Non-Solvable Quantum Spin Chains" [citation to verify], and "Drude Weight in Non Solvable Quantum Spin Chains" [citation to verify]. The setting I know is a weak, short-range, spinless chain near an XX-type band with two Fermi points away from a band edge, with the velocity and Fermi momentum handled by renormalization. The conclusions concern critical exponents and response relations, including the relation between Drude weight, compressibility and velocity. The spinless two-point weak regime is relevant to \(n=1\). The many independent Fermi edges, time-dependent higher kernels and parity-summed torus asymptotic (17) are separate requirements. I would check the precise filling, parity and interaction restrictions before using even the one-channel estimates.
* Benfatto, Falco and Mastropietro, "Universality of one-dimensional Fermi systems, I. Response functions and critical exponents" and "II. The Luttinger liquid structure" [citation to verify]. The extended Hubbard setting has spin, two Fermi momenta with spin degeneracy, weak short-range interactions, away from half filling and with a sign condition controlling spin backscattering in the regime of the Luttinger liquid result. Charge and spin responses, anomalous exponents and possible logarithms there are different data from the free energy including its finite torus zero modes here. Our bands are nondegenerate at the individual crossings, generic in chirality, and the induced couplings have no such imposed spin symmetry or sign condition.
* Antinucci, Mastropietro and Porta, "Universal Edge Transport in Interacting Hall Systems" [citation to verify], and related multichannel edge work by Mastropietro, Porta and collaborators [citation to verify, including authorship and the number and chirality of channels admitted in each extension]. The Hall setting uses a gapped bulk and hypotheses on edge bands, crossing velocities, separation and weak interactions. In versions with a single chiral branch per edge, spatial separation of opposite edges removes the co-located opposite-mover problem. Work allowing more branches would be especially relevant for running couplings and Ward identities. I cannot verify a theorem for arbitrary co-located right and left movers with no symmetry relating their speeds. An edge transport or correlation theorem would still need an unnormalized finite torus partition function result to give (17). The cell gap here is a local auxiliary gap and satisfies no Hall bulk hypothesis by itself.
* Giuliani and Mastropietro, "Universal finite size corrections and the central charge in non-solvable Ising models" [citation to verify]. This is the closest finite-size conclusion I know. The hypotheses I recall are a planar Ising model at the tuned critical temperature with a weak finite-range perturbation of the solvable interaction, with symmetry and sign restrictions to be checked. The long-cylinder free energy has the Ising \(c=1/2\) correction. A single critical Majorana sector without the present marginal current matrix and with discrete spin structures fixed by the Ising model does not supply a theorem for displaced Fermi seas with movable chemical potentials. A proof of a cylinder coefficient also need not give all fixed-aspect traces or low levels.
* Giuliani, Mastropietro and Toninelli on interacting dimers and the Haldane relation [citation to verify]. Weak local perturbations of a critical bipartite dimer model with simple free zeros lead to Gaussian height and exponent results. These are relevant for massless fermionic actions and anomalous dimensions. The dimer hypotheses and height observables do not identify (17) for general charged lattice fermions.

The points to check in any stronger reference are (i) general short-range kernels in space and imaginary time with the charge symmetry here, (ii) arbitrary fixed many distinct momenta, unequal signed velocities, counterterms determined for fixed microscopic couplings, and (iii) absolute bulk-subtracted torus traces, including the sectors with near-zero or zero mesh modes. A proof only for instantaneous Hamiltonians would require another transfer step. A proof of Haldane relations or a power-law two-point function alone would leave (iii) open.

## 14. Checks

[proved] The integer test in `check_seams.py` uses one logical mode and one dummy mode per site. Fix a tile partition of each row and allow every vertical link to carry a dummy. An occupation configuration \(B\) is a bit mask on vertical links. The parity map sends \(B\) to the vector of its incident sums modulo two at each tile. The test takes every pair of masks for data and dummy with equal parity maps. This tests the sign identity on a larger class than the charge-conserving histories. Every closed product of the corresponding spin matrix units has trace one. The exterior sign is computed by counting inversions into the order \(\psi,\bar\psi\) for each occupied link. To contract just the dummies in a component, sort all generators and then undo the sort of the data subsequence. The script tests both parity projectors separately and their sum. On the three stated tilings it checked 8192, 16384 and 8192 histories respectively, including ones with odd data tiles. All passed. For the two disconnected spatial components the seam sign of a closed history is always even because each continued occupation appears twice. An initial coverage assertion requiring odd winding in that geometry was incorrect and was removed in favor of this test.

[heuristic] The floating-point tests in `check_rings.py` are independent of the stored root data. For \(n=2\) they use \(D=10000,\ w=1/2,\ q=1/16,\ \epsilon=\eta=10^{-6}\). They construct the full \(36\)-dimensional product inverse and solve the determinant quartic for \(z=e^{ik}\), with the leading coefficient first. The two working precisions agree on
\[
 \delta_2\simeq 0.0053241660292611,\qquad
 \delta_4\simeq 2.9770754782543\,10^{-7},\qquad
 \min_a v_a^0\simeq 7.9790071682672\,10^{-7}.
\]
The speeds use Euclidean-normalized zero eigenvectors of (1). These are checks of the leading symbol only.

[heuristic] For the free rings the test uses bands \(2A(\cos k_F-\cos(k-\theta))\), with bulk integral \(2A(k_F\cos k_F-\sin k_F)/\pi\) per band. On each mesh fill the negative energies and, if necessary, reverse the least expensive occupation to get the required parity. To count all excitations, for a level of absolute energy \(e\) and time \(Mt\), update the even and odd flip weights by \((a,b)\mapsto(a+f b,b+f a)\) with \(f=e^{-Mte}\). This avoids subtracting two large determinants. The comparison computes the minimum and sum over (16) by keeping the two parity classes separately as each coordinate is added. It includes 33 consecutive choices about each nearest coordinate and oscillator harmonics through 99. For \(M=1200,1201\) in the one-band example the normalized energies in section 10 were approximately \(-0.08333340,-0.05551830\). For two offset bands the script also checks both parities of \(M\) against (17) and (18). All tolerances passed. No finite computation enters the limit arguments.
