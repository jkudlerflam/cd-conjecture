# A uniform doubling estimate for the XYZ chain

## 1. Statement and reductions

[proved] For Pauli matrices, let
\[
 h=J_x XX+J_y YY+J_z ZZ,\qquad
 E_N=\min\operatorname{spec}\sum_{j=1}^N h_{j,j+1}.
\]
We include both oriented terms for \(N=2\). For every real triple and every \(N\ge2\),
\[
 N(E_{2N}-2E_N)_+\le550\pi M.                                    \tag{1}
\]
For even \(N\), or for \(J_xJ_yJ_z\le0\), one can replace 550 by 500.
The constants are upper estimates. There is no assumption about the infrared theory or the size of a gap.

Write \(A\ge B\ge |C|\) for the ordered magnitudes, with the sign of \(C\) equal to the sign of the product. Axis permutations are allowed, since signs of individual axes can be chosen to make the frame right handed. We have
\[
 M=A+B.
\]
Indeed, conjugation by swap reverses the telescoping term. The half-spread is convex by the maximum and minimum Rayleigh formulas, so averaging with the swapped bond minimizes it at zero telescoping term. The scalar shift is immaterial. The three Pauli products commute, and their joint eigenvalues are the four sign triples of product \(-1\), as is seen in the Bell basis. Each pair differs in two signs. The largest difference is twice the sum of the largest two magnitudes. This also covers zero couplings. If \(M=0\) we use the unnormalized inequality (1).

Denote by \(F_N\) the energy for
\[
                         -A XX-B YY+C ZZ.                             \tag{2}
\]
On an even ring staggered rotations by \(\pi\) about a principal axis reverse either pair of transverse signs, so \(E_N=F_N\). On an odd ring at negative product we have \(E_N\ge F_N\). The all-negative case already has equality. Otherwise take the negative axis as the diagonal axis and call the two positive couplings \(p\ge q\). The two flip entries are \(p+q,p-q\). Replacing each coefficient of a trial wave function by its modulus and the two entries by their negatives can only decrease the Rayleigh quotient. The resulting three couplings are all negative. Reorder them to get (2).

For nonnegative product and odd \(N\), we will use
\[
                        E_N\ge (E_{N-1}+E_{N+1})/2.                   \tag{3}
\]
Here is a proof for the original signs. Choose an antiunitary \(U\) on a spin sending each Pauli matrix \(S_a\) to \(-\operatorname{sign}(J_a) S_a\) for the nonzero couplings. Choose any unused signs to give determinant \(-1\). Complex conjugation flips just the \(Y\) sign, and a Pauli rotation supplies any remaining pair of flips. The internal open Hamiltonian is invariant under the induced antiunitary on a segment (complex conjugate once in the product basis and apply the local unitaries). Order two segments of lengths \(l,m\) from the same cut toward the opposite cut. Across the cuts the interactions are sums of
\(-|J_a|S_a\otimes U S_a U^{-1}\)
at corresponding ends.

For clarity expand the trace of the Gibbs operator at inverse temperature \(s>0\) in these cross terms. With \(H_0\) the two open segments and \(-V\) their coupling, integrate the derivative of
\(e^{-(s-t)H_0}e^{-t(H_0-V)}\) from 0 to \(s\) and iterate. At order \(k\) the labels are times \(0<t_1<\cdots<t_k<s\), ends and axes. The weight is \(\prod_i |J_{a_i}|\) times Lebesgue measure on this simplex. The integrand is \(f_l\overline{f_m}\), with \(f_l\) the open-segment trace with the labeled end operators inserted among the open evolutions of durations \(t_1,t_2-t_1,\ldots,s-t_k\) in time order. Antiunitarity supplies the conjugation. The series converges absolutely by the exponential norm bound and simplex volume \(s^k/k!\). The squared norms are the traces for lengths \(2l,2m\), including the two bonds when a segment has one site. Cauchy-Schwarz gives \(Z_{l+m}^2\le Z_{2l}Z_{2m}\). Taking \(-s^{-1}\log\) and sending \(s\) to infinity gives (3) for \(l,m=(N\mp1)/2\), since the trace lies between \(e^{-sE}\) and the dimension times that quantity.

It remains to prove the following estimate for strict inequalities \(A>B>|C|\). There is a common number \(e\) such that
\[
              |F_N-Ne|\le 200\pi M/N                                  \tag{4}
\]
for every even \(N\), and also for odd \(N\) if \(C\le0\).
The proof constructs the finite-size counting formula in Sections 2 to 7 and estimates it in Sections 8 to 10. Section 11 assembles the answer. We derive the transfer relations used below. No Bethe completeness, thermodynamic root hypothesis or finite-size asymptotic expansion is used.

## 2. Elliptic coordinates

Use \(P>0\), \(0<\gamma<\pi\). Write \(H,\Theta\) for the following theta functions, with imaginary period parameter \(2P\),
\[
 H(z)=2\sum_{j\ge0}(-1)^j e^{-2P(j+1/2)^2}\sin((2j+1)z),\qquad
 \Theta(z)=\sum_{j\in\mathbb Z}(-1)^j e^{-2Pj^2}e^{2ijz}.
\]
Set \(h_0(z)=H(z)\Theta(z)\), \(r(z)=H(z)/\Theta(z)\) and \(v(z)=(H(z),\Theta(z))^t\). Here \(h_0\) is a scalar function. The bond is always denoted by \(h\). The series and their derivatives converge locally uniformly. Index shifts give
\[
 v(z+\pi)=-Z v(z),\qquad v(z+iP)=i e^{P/2-iz} X v(z).
                                                                    \tag{5}
\]
Thus \(H\) and \(\Theta\) both acquire \(-e^{2P-2iz}\) under \(2iP\). The product \(h_0\) acquires \(-e^{P-2iz}\) under \(iP\).

We spell out the theta facts we need. An entire nonzero function with constant nonzero multiplier under \(\pi\) and multiplier \(c e^{-2id z}\) under \(iT\), \(T>0\), has \(d\) zeros per rectangle, with multiplicity. Integrate its logarithmic derivative around a translated rectangle avoiding zeros. The vertical sides cancel and the horizontal sides give \(2\pi i d\). In particular \(H\) has a single simple zero at 0 modulo \(\pi,2iP\), and \(\Theta\) a single simple zero at \(iP\). Their signs on \((0,\pi)\) are positive by continuity from large \(P\). When two such functions have the same divisor and constant ratios of their multipliers, the logarithmic derivative of their quotient is entire and doubly periodic, hence constant. With identical multipliers the quotient itself is constant.

Write \(k=r(\pi/2)\). It lies in \((0,1)\), tends to zero at large \(P\) and to one at small \(P\). In fact the numerator and denominator are the sums of \(e^{-2P x^2}\) over the half-shifted and unshifted integer grids. The latter is strictly larger. To see this, the period-one sum of the Gaussian translated by \(u\) has Fourier coefficients \(\sqrt{\pi/(2P)}e^{-\pi^2 j^2/(2P)}\), all positive. They follow by unfolding the integral, differentiating the Gaussian transform and integrating by parts, with its value at zero given by squaring the integral and using polar coordinates. The series converges absolutely, and also gives the small-\(P\) limit of the ratio.

The elliptic function \(r^2\) has degree two on \(\pi,2iP\), with a double pole at \(iP\). Its values at \(\pi/2,\pi/2+iP\) are \(k^2,k^{-2}\) and its derivative vanishes there by reflection and (5). Each of these values therefore occurs twice at the indicated point, counting multiplicities (apply the same zero count to \(H^2-c\Theta^2\)). It follows that
\[
             r'(z)^2=r'(0)^2(1-r(z)^2/k^2)(1-k^2 r(z)^2).             \tag{6}
\]
Indeed the quotient of the left side by the two factors is doubly periodic with removable singularities at the two branch points and the pole. Evaluate it at 0. Thus \(r\) increases on \([0,\pi/2]\), \(r(\pi-z)=r(z)\), and
\[
       r(\gamma)\le r'(0)\delta,\qquad \delta=\min(\gamma,\pi-\gamma).
                                                                    \tag{7}
\]

Use the real symmetric matrix
\[
 R(u)=\begin{pmatrix}a&0&0&d\\0&b&c&0\\0&c&b&0\\d&0&0&a\end{pmatrix},
 \quad
 (a,b,c,d)=\frac{\Theta(\gamma)\Theta(u)\Theta(u+\gamma)}{\Theta(0)}
 (r(u+\gamma),r(u),r(\gamma),r(\gamma)r(u)r(u+\gamma)).
                                                                    \tag{8}
\]
The entries are entire after cancellation. With \(S\) the swap, \(R(0)=h_0(\gamma)S\), and direct differentiation gives
\[
 \frac{S R'(0)}{h_0(\gamma)}
  =c_0 I+A XX+B YY+C ZZ,
 \quad c_0=\frac{h_0'(\gamma)}{2h_0(\gamma)},\quad
 M=\frac{r'(0)}{r(\gamma)},\quad
 A,B=\tfrac{M}{2}(1\pm r(\gamma)^2),\quad C=\frac{r'(\gamma)}{2r(\gamma)}.       \tag{9}
\]
Here \(a'/h_0=H'/H\), \(c'/h_0=\Theta'/\Theta\) at \(u=0\), with scalar functions evaluated at \(\gamma\), and \(b'/h_0=M,d'/h_0=M r(\gamma)^2\). In these units \(M\ge1/\delta\).

This covers the strict chamber up to a common positive factor. Given \(w=(A-B)/(A+B)\in(0,1)\), take \(k^2\) between \(w\) and 1. At \(r(\gamma)^2=w\), (6) gives
\[
             2|C|/M=\sqrt{(1-w/k^2)(1-k^2 w)} .
\]
This varies continuously from zero to \(1-w\) in the limit. Choose \(P\) giving the required \(k\) and choose the side of \(\pi/2\) for the sign of \(C\). Conversely (6) gives \(|C|<B\) for finite \(P\) and interior \(\gamma\). In particular \(C\le0\) corresponds to \(\gamma\ge\pi/2\).

## 3. Local transfer identities

The basic identity is
\[
 R(u)\big[v(s)\otimes v(s+\epsilon(u+\gamma))\big]
  =h_0(u+\gamma)v(s+\epsilon\gamma)\otimes v(s+\epsilon u),
 \qquad \epsilon=\pm1 .                                              \tag{10}
\]
For the plus sign put \(s=0\). The four components on the left are
\(\Theta(0)(d\Theta(u+\gamma),cH(u+\gamma),bH(u+\gamma),a\Theta(u+\gamma))\).
Substitution verifies the identity. Interchanging factors and applying \(Z\otimes Z\) gives the other evaluation at \(s=-u-\gamma\), since \(v(-s)=-Z v(s)\). Both evaluations repeat at their \(iP\) translates by (5), commutation with \(X\otimes X\), and equality of the sums of the two arguments on the two sides. Each component of the difference has degree two in \(s\) on \(\pi,2iP\), with the same multipliers in all its terms. Four distinct zeros force vanishing. Exceptional coincidences follow by continuity. Simultaneous negation of the spinor arguments gives the minus sign.

For reference we prove Yang-Baxter in the convention used here,
\[
 R_{12}(u)R_{13}(u+w)R_{23}(w)
   = R_{23}(w)R_{13}(u+w)R_{12}(u).                                \tag{11}
\]
Act on spinors with arguments \(s,s+u+\gamma,s+u+w+2\gamma\). In either order (10) increases the argument of the first member of the acted-on pair by \(\gamma\) and decreases that of the second by \(\gamma\). The required differences at all three steps are the spectral parameters plus \(\gamma\). The final arguments and three scalar factors agree. Both products preserve parity, and their difference is skew symmetric by transposition. In the block with zero or two up spins the three components with two up spins are, after division by the three \(\Theta\)'s, the three pairwise products of the corresponding \(r\)'s. They are independent functions of \(s\), since setting one argument to zero leaves just one nonzero product for generic parameters. Hence the kernel in this block has dimension at least three. Commutation with \(X^{\otimes3}\) gives the same conclusion in the other block. A skew matrix of rank at most one vanishes, since any nonzero off-diagonal entry would give a nonsingular two by two minor. This proves (11), including exceptional parameters by continuity.

Put \(\kappa=(-1)^N\), \(G=\operatorname{diag}(1,\kappa)\), and form
\[
 \mathcal T(u)=\operatorname{tr}_a G_a R_{aN}(u)\cdots R_{a1}(u).
\]
Using (11) through the sites intertwines the two orders of the auxiliary products at \(u,w\) by \(R_{ab}(u-w)\). This matrix commutes with \(G_aG_b\), and is invertible near \(u=w\) by regularity. Taking both traces proves commutation of the transfer matrices there and then everywhere by analyticity. They also commute with \(Z^{\otimes N}\) by simultaneous \(Z\) invariance of each factor and the diagonal twist.

At zero the auxiliary swaps give
\(\mathcal T(0)=h_0(\gamma)^N G_1 U\)
where \(U\) shifts spins one step toward increasing labels. The logarithmic derivative \(\mathcal T(0)^{-1}\mathcal T'(0)\) is the sum of the bonds in (9), with the last bond conjugated by \(G\) on one end. Indeed write each factor as \(S_{aj}h_0(\gamma)(I+u S_{aj} R'_{aj}(0)/h_0(\gamma)+O(u^2))\). For \(j>1\) the incoming auxiliary spin is the old spin \(j-1\), so the linear term before the shift acts on \(j-1,j\). For \(j=1\) it is the last spin acted on by \(G\), giving the conjugated term after the shift is removed. This argument also gives the two terms for \(N=2\). Conjugating by \(W=\prod_{j\ {\rm even}}Z_j\) changes the signs of both transverse couplings on every bond, including the boundary once the twist is included. The result is (2) plus \(Nc_0\).

We give the ground-sector argument explicitly. In a fixed \(Z^{\otimes N}\) sector of (2), the two flip amplitudes \(-A\pm B\) are strictly negative. Adjacent pair flips span all even bit changes, since a string of them flips its endpoints. The ground vector is unique in that sector and can be chosen strictly positive. In fact taking moduli cannot raise the energy, and the eigenvalue equation at a zero component of a nonnegative minimizer forces its neighbors to vanish. Connectedness rules this out. Two independent minimizers would have a nonzero linear combination with a zero component, again impossible after taking moduli. This vector is translation invariant. For odd \(N\), \(X^{\otimes N}\) exchanges the sectors with equal energy. Use the negative parity sector.

For even \(N=2n\), \(X^{\otimes N}\) preserves each sector and fixes the positive vector. All ground states are therefore in the positive \(X^{\otimes N}\) sector. Change axes cyclically so the Hamiltonian becomes \(-A ZZ-B XX+C YY\). In the even down-spin sector its flip entries \(-B\pm C\) are strictly negative, so there is just one ground vector, invariant under the new global \(X\). The old global \(Z\) becomes the new global \(Y\), which on this sector equals \(i^N X^{\otimes N}\) by \(Y=iXZ\). Thus the original parity is \((-1)^n\).

Let \(\psi\) be the chosen positive vector transformed by \(W\), normalized, and set
\[
 s_N=\begin{cases}(-1)^{N/2}&N\text{ even},\\-1&N\text{ odd}.\end{cases}
\]
In its parity sector both the row and the column of this simple eigenvalue are invariant lines for \(\mathcal T(u)\) because it commutes with the logarithmic derivative and parity. Write \(t(z)\) for the scalar, centered at \(z=u+\gamma/2\). We have
\[
 t(\gamma/2)=s_N h_0(\gamma)^N,\qquad F_N=t'(\gamma/2)/t(\gamma/2)-Nc_0.       \tag{12}
\]
The first equality follows from \(W G_1 U W= Z^{\otimes N} U\), since the two alternating sets cover the ring with site 1 supplied by the twist on odd rings.

From (5), (8) and crossing,
\[
 \begin{aligned}
 t(z+\pi)&=(-1)^N t(z),\qquad
 t(z+iP)=e^{NP-2iNz}t(z),\qquad t(-z)=t(z),\\
 R(u)^{t_a}&=-Y_a R(-u-\gamma)Y_a .
 \end{aligned} \tag{13}
\]
For the real shift the local matrix transforms to \(-Z_a R Z_a\), and for the imaginary shift to \(-e^{P-2iz} X_a R X_a\), with \(XGX=\kappa G\). For crossing, substitution interchanges \(a,b\) with minus signs and leaves \(c,d\) unchanged at \(-u-\gamma\), giving the displayed partial transpose. Transposing in the auxiliary trace reverses the factors because distinct physical sites commute. Site reversal restores the order, and \(Y G Y=\kappa G\) cancels the sign \((-1)^N\). The chosen ground line is invariant under site reversal, which preserves the single twisted seam and parity. This proves the scalar evenness.

We will need a local inversion relation on odd rings. The following proof works at both parities,
\[
 t(u+\gamma/2)t(u-\gamma/2)
     =\kappa [h_0(u+\gamma)h_0(u-\gamma)]^N+O(u^N).                      \tag{14}
\]
On two auxiliary spins, the kernel of \(R_{ab}(\gamma)\) is the singlet line for generic \(\gamma\), by (8) with \(b=c\). Thus (11) makes this line times the site invariant under
\(R_{aj}(u)R_{bj}(u-\gamma)\). On it the action is scalar by simultaneous Pauli symmetries, and the coefficient on input \((|\uparrow\downarrow\rangle-|\downarrow\uparrow\rangle)|\uparrow\rangle\) is
\[
 a(u)b(u-\gamma)-d(u)d(u-\gamma)=h_0(u+\gamma)h_0(u-\gamma).
\]
Here we used
\[
 \Theta(0)^2\Theta(u+\gamma)\Theta(u-\gamma)
 =\Theta(\gamma)^2\Theta(u)^2-H(\gamma)^2H(u)^2 .
\]
The difference is even of degree two in \(u\) on \(\pi,2iP\), vanishes to second order at 0 and also vanishes at \(iP\) by (5). At \(u=0\) the local product has image in the singlet line times the site, since \(R(-\gamma)\) is proportional to the antisymmetric projector and the other factor swaps. Its action on the quotient is therefore \(O(u)\). In the product of transfer matrices regroup the two factors at each site. The quotient contributes \(O(u^N)\), and \(G_aG_b\) acts on the singlet by \(\kappa\). This proves (14), with special \(\gamma\) included by continuity.

## 4. The scalar equation and the even ring

Use
\[
  (m,T)=
  \begin{cases}(N/2,P)&N\text{ even},\\ (N,2P)&N\text{ odd},\end{cases}
  \qquad
  g(z)=\begin{cases}h_0(z)&N\text{ even},\\H(z)&N\text{ odd} .\end{cases}
\]
The scalar equation of interest for a nonzero entire \(q\) is
\[
 \begin{aligned}
 t(z)q(z)&=h_0(z+\gamma/2)^N q(z-\gamma)
            +\kappa h_0(z-\gamma/2)^N q(z+\gamma),\\
 q(z+\pi)&=s_N q(z),\qquad
 q(z+iT)=s_N e^{mT-2imz}q(z).
 \end{aligned} \tag{15}
\]
In particular \(q\) has \(m\) zeros on this rectangle. Recall that \(s_N=(-1)^m\).

For even \(N\), propagate (10) through the auxiliary walk with successive arguments \(0,\gamma,0,\gamma,\ldots,0\). Write \(s\) for the incoming argument, \(s'=s+\epsilon\gamma\) for the outgoing one, and \(y=s+\epsilon(u+\gamma)\) for the site argument. The input auxiliary line generated by \(v(s)\) maps into the line generated by \(v(s')\), leaving the site spinor \(h_0(u+\gamma)v(y-\epsilon\gamma)\). The one-dimensional quotient in the auxiliary variable gives the site spinor \(h_0(u)v(y+\epsilon\gamma)\). To check the quotient, use the covector \(v(s')^t iY\) annihilating the outgoing line. Transposing the auxiliary indices and using (13) reduces this evaluation to minus the action of \(R(-u-\gamma)\) on \(v(s')\otimes v(y)\), with the alternating form on the outgoing auxiliary vector. Now \(y=s'+(-\epsilon)(-u)\). Formula (10) gives \(v(s)\), the site argument \(y+\epsilon\gamma\), and scalar \(-h_0(-u)=h_0(u)\). Thus the quotient is measured with the incoming covector \(v(s)^t iY\), with no extra factor.

The auxiliary trace adds the two diagonal contributions since the walk closes. In centered variables the input product and its projection are
\[
 \Phi(z)=\big[v(z+\gamma/2)\otimes v(\gamma/2-z)\big]^{\otimes m},
 \qquad q(z)=\langle\psi|\Phi(z)\rangle .
\]
The output products are \(\Phi(z-\gamma),\Phi(z+\gamma)\), giving (15). For small positive \(u\), \(W\Phi(z)\) has coefficients all of the same nonzero sign. This follows from the arguments \(u+\gamma,-u\) and positivity on \((0,\pi)\). Hence the projection is nonzero. Under \(\pi\) translation use parity. Under \(iP\) translation (5) and its inverse give a scalar \(e^{P-2iz}\) for each pair and an overall \(X^{\otimes N}\), whose eigenvalue on \(\psi\) is \((-1)^m\) because of \(W\). These are the required multipliers.

For later use, \(q(-z)=s_N q(z)\) here. Changing \(z\) to \(-z\) in \(\Phi\) translates it one site, and \(U\psi=s_N\psi\) for the even ring by (12). On odd rings the walk does not close. We construct a trial scalar from the equation and prove the required spectral identification by (14) in Section 6.

## 5. Real counting data

For \(0<\alpha<2\pi\) and \(D>0\) put
\[
 a_\alpha(x)=\frac{\sin\alpha}{\pi(\cosh(2x)-\cos\alpha)},\qquad
 a_{\alpha,D}(x)=\sum_{j\in\mathbb Z}a_\alpha(x+jD),\qquad
 p_{\alpha,D}(x)=\int_0^x a_{\alpha,D}(v)\,dv.                         \tag{16}
\]
If \(g_D\) is \(h_0\) for \(D=P\) or \(H\) for \(D=2P\), then
\[
 \frac{g_D(\alpha/2+ix)}{g_D(\alpha/2-ix)}
       =e^{2\pi i p_{\alpha,D}(x)},\qquad
 \operatorname{Re}\frac{g_D'}{g_D}(\alpha/2+ix)=\pi a_{\alpha,D}(x).    \tag{17}
\]
Indeed the paired sum of \(\cot(z+ijD)\) over \(-k\le j\le k\) converges locally away from poles by the exponential approach to \(\mp i\) at the two ends. The limit is odd, has the same simple poles and residues as \(g_D'/g_D\), and has the same shifts, zero change under \(\pi\) and \(-2i\) change under \(iD\). The difference is entire, doubly periodic and odd, hence zero. Taking real parts gives (17), and integrating the logarithmic derivative gives its first equality.

Use the levels \(I_j=j-(m+1)/2\), \(1\le j\le m\). The equations are
\[
 Z(x)=N p_{\gamma,P}(x)-\sum_{j=1}^m p_{2\gamma,T}(x-x_j),\qquad
 Z(x_j)=I_j.                                                        \tag{18}
\]
We seek the symmetric ordered solution in \((-T/2,T/2)\) continued from \(\gamma=\pi/2\). The integral of \(a_\alpha\) is \(1-\alpha/\pi\), by substituting \(\tanh x\) or using the transform below. Thus
\(Z(x+T)=Z(x)+m\).
For symmetric points \(Z\) is odd. At the free point the second term vanishes, and \(Z\) is strictly increasing with endpoints \(\pm m/2\). There is a unique solution and the Jacobian is diagonal positive, so an analytic branch exists locally. All the series for the equations are real analytic in the interior parameters and variables, by exponential convergence on small complex neighborhoods (use straight segments for local primitives).

For any such branch define
\[
 q_*(z)=\prod_{j=1}^m g(z-ix_j),\qquad
 t_*(z)=
 \frac{h_0(z+\gamma/2)^N q_*(z-\gamma)+
       \kappa h_0(z-\gamma/2)^N q_*(z+\gamma)}{q_*(z)}.              \tag{19}
\]
Symmetry gives \(\sum x_j=0\), hence \(q_*\) has the multipliers in (15) and parity \(s_N\). The numerator vanishes at each \(ix_j\). In fact dividing out nonzero factors there reduces its vanishing to
\[
 \left(\frac{h_0(\gamma/2+ix_j)}{h_0(\gamma/2-ix_j)}\right)^N
 \prod_k\frac{g(\gamma-i(x_j-x_k))}{g(\gamma+i(x_j-x_k))}
       =(-1)^{m+1},
\]
which follows from (17) and (18). The same is true at every translate by the multipliers, since the shifts \(\pm\gamma\) in the two terms cancel the phases from \(\pm\gamma/2\). All poles are removable. Thus \(t_*\) is entire, even, with the same multipliers as \(t\) on \(\pi,iT\). For odd \(N\) we use only the \(2iP\) shift here, which gives \(e^{4NP-4iNz}\), and do not assume the \(iP\) shift of the trial scalar. At \(z=\gamma/2\) it has the value in (12). Differentiating there, the second term has a zero of order \(N\ge2\), and (17) gives
\[
 \frac{t_*'(\gamma/2)}{t_*(\gamma/2)}-Nc_0
   =N c_0-2\pi\sum_{j=1}^m a_{\gamma,T}(x_j).                        \tag{20}
\]
We next prove that (20) is \(F_N\) near the free point. Continuation of this equality is addressed in Section 7.

## 6. Selection at the free point and local spectral identification

### 6.1. The odd inversion comparison

Let \(N\) be odd. Form the difference
\[
 D(u)=t(u+\gamma/2)t(u-\gamma/2)
        -t_*(u+\gamma/2)t_*(u-\gamma/2).
\]
It is even, has real period \(\pi\), and multiplier \(e^{8NP-8iNu}\) under \(2iP\). It has order at least \(N\) at both \(u=0\) and \(u=iP\). For the physical product use (14) and (13). The leading expression in (14) transforms in the same way as that product under \(iP\). For the trial product use (19). In the expansion the terms containing \(h_0(u)^N\) vanish to order at least \(N\) at either point. The remaining term is the one displayed in (14), because the two ratios of \(q_*\)'s cancel, and the denominators are nonzero at these points by the real parts of the roots. Evenness raises the order at zero to at least \(N+1\). At \(iP\), \(D(iP+w)=e^{-8iNw}D(iP-w)\), so its first nonzero order must again be even.

Set \(\gamma=\pi/2\). Translating \(u\) by \(\pi/2\) interchanges the two factors of each product up to the sign \((-1)^N\). This adds two more zeros of order at least \(N+1\). Their total multiplicity exceeds the degree \(4N\) on \(\pi,2iP\). Consequently the two products agree at the free point.

### 6.2. Permitted zeros and the energy minimum

In this subsection \(\gamma=\pi/2\) for either parity. Set
\[
 B_*(z)=h_0(z+\pi/4)^N+\kappa s_N h_0(z-\pi/4)^N.
\]
By (15) on even rings and (19) on both, multiplication at a half real period cancels the two \(q\) ratios. The odd comparison just proved supplies the same physical identity,
\[
        t(z)t(z+\pi/2)=t_*(z)t_*(z+\pi/2)
             =s_N B_*(z) B_*(z+\pi/2).                             \tag{21}
\]
Here \(q(z+\pi/2)=s_N q(z-\pi/2)\). The function \(B_*\) has degree \(2m\) on \(\pi,iT\), since the two terms have the same multipliers on this rectangle at the free point. It is nonzero at \(\pi/4\). Its zeros are
\[
 \begin{array}{ll}
 z=ix,          & e^{2\pi iN p_{\pi/2,P}(x)}=-s_N,\\
 z=\pi/2+iy,    & e^{2\pi iN p_{\pi/2,P}(y)}=-\kappa s_N .
 \end{array}                                                       \tag{22}
\]
For the second line use \(h_0(\pi-z)=h_0(z)\). Each line has \(m\) simple zeros modulo \(iT\) by strict monotonicity and the increment of the phase, exhausting the degree. The first line is the root set in (18). Thus \(t_*\) has all its \(2m\) zeros on the second vertical line, since (19) replaces the first set by its translate by \(\pi/2\).

We show that the same is true for \(t\) at sufficiently large finite \(P\), for each fixed \(N\). By (21), on the two lines together it has, at each imaginary coordinate, a total multiplicity specified by the combined lists of \(x,y\) in (22). A zero at \(ix\) contributes \(+\pi a_{\pi/2,T}(x)\) to the real part of \(t'/t\) at \(\pi/4\), and a zero at \(\pi/2+ix\) contributes its negative. To see this, factor the zeros using translates of \(g_T\). The residual logarithmic derivative is constant by the rectangle argument in Section 2, and purely imaginary since the real-period multiplier of the quotient has unit modulus. Equation (17) now applies. Also \(c_0=0\) here. Hence \(t_*\) realizes the smallest possible logarithmic derivative for the allowed zero locations.

The minimum and the cost of a wrong assignment can be compared in the limit \(P\to\infty\) without any statement uniform in \(N\). On \([-P/2,P/2]\), \(p_{\pi/2,P}\) increases from \(-1/4\) to \(1/4\). Both grids in (22) avoid these endpoints. For even \(N\) they coincide, with levels \(N p\) integral for odd \(m\) and half-integral for even \(m\). For odd \(N\) one is integral and one half-integral, and \(N/4\) is neither. For each grid point on this central interval the rapidity stays bounded, since the primitive converges on compact sets to
\[
                 \pi^{-1}\arctan(\tanh x)
\]
with full open range \((-1/4,1/4)\). For \(k=2\pi p\), its weight \(\pi a_{\pi/2,T}\) tends to \(\operatorname{sech}(2x)=\cos k>0\) at the limiting rapidity. On odd rings the remaining points on the double period are translates by \(P\) of central points of the other grid, with weight tending to zero. This follows from the increment \(p(x+P)-p(x)=1/2\). If the physical \(t\) has a zero on the first line, (13) puts one on that line in the central interval. Thus there is a strictly positive cost at fixed \(N\) bounded away from zero as \(P\to\infty\).

For completeness, the minimum allowed derivative tends to the energy of a concrete trial state. The limiting bond (2) is \(-(XX+YY)/2\) by the series and (9). In the ordered down-spin coordinates use the Slater determinant of the plane waves at the central momenta of the first list. There are \(m=N/2\) such momenta for even \(N\), and an odd number for odd \(N\) because the latter central grid is integral and symmetric about 0. If their count is \(l\), then \(e^{ikN}=(-1)^{l-1}\) in either case. The trial vector is nonzero by orthogonality of the waves. Each coordinate hop has coefficient \(-1\), a collision gives a vanishing determinant, and moving through the seam gives the cyclic reordering sign \((-1)^{l-1}\), canceled by the wave multiplier. Thus its energy is \(-2\sum\cos k\), including both hops when \(N=2\). This is the limiting minimum just computed. Indeed on even rings the two lists coincide. On odd rings the sum of positive cosines on the integer grid equals that on the half-integer grid, since adding \(\pi\) exchanges the full grids and reverses cosine, and the sum on each full grid is zero by a geometric series. Here the momenta on a full grid are taken modulo \(2\pi\).

At fixed \(N\) the limiting trial energy bounds the limsup of the actual ground energy by continuity of its expectation. Therefore the positive cost of any first-line zero excludes such a zero for all sufficiently large \(P\). Now \(t=t_*\) at the free point for these \(P\), by the identical divisors, identical multipliers and (12).

### 6.3. Passing to a neighborhood

Fix any such large \(P\). On even rings, (15) at the free point gives \(t(z)q(z)=B_*(z)q(z-\pi/2)\). Since \(t\) has no first-line zero, \(q\) has all the \(m\) simple first-line zeros from (22). The ground projection and the simple zeros depend real analytically on the parameters locally. For the projection one may fix the phase by the positive component in the staggered basis and solve the simple eigenvector equation with that component fixed. Its linearization on the orthogonal complement of the eigenvector is invertible, and the remaining component determines the eigenvalue. The same reasoning gives real analyticity of \(t\) and \(F_N\) throughout the strict chamber at fixed parity. The zeros of \(q\) remain on the imaginary line by real coefficients on the real axis and \(q(-z)=s_N q(z)\), since each zero near its old location must be fixed by \(z\mapsto-\bar z\). They remain paired and off the ends of the chosen interval. Dividing by their product of \(g\)'s leaves an entire periodic quotient with identical multipliers, hence a constant. Evaluating (15) at these zeros gives (18) by continuity of the phase levels fixed at the free point. The local implicit solution therefore gives (20).

On odd rings use a Taylor argument at \(\gamma=\pi/2\). Both \(t,t_*\) are analytic locally in \(\gamma\), with entire coefficients in \(z\). For \(t_*\) the removable zeros in (19) are simple in the denominator and vary analytically, so division is analytic also there. If they first differ at some positive order, denote the coefficient of \(t-t_*\) at that order by \(f\), and their common value at the free point by \(t_0\). The corresponding coefficient of \(D(u)\) is
\[
     f(u+\pi/4)t_0(u-\pi/4)+t_0(u+\pi/4)f(u-\pi/4).
\]
Argument-shift derivatives of lower differences vanish. This coefficient still vanishes to order \(N+1\) at \(0,iP\) and repeats up to sign at the half real period. The degree count in Section 6.1 forces it to vanish identically. Since the divisor of \(t_0\) is disjoint from its translate by \(\pi/2\), \(f\) vanishes at every zero of \(t_0\) to at least the same order. The quotient \(f/t_0\) is entire and doubly periodic on the doubled rectangle, hence constant. The displayed identity makes that constant zero, a contradiction. This proves (20) locally on odd rings as well.

The argument holds for every sufficiently large \(P\) at this fixed \(N\). There is no need to track the size of that neighborhood. We next continue an identity of real analytic functions.

## 7. Continuation and the outer gap

Use line convolution with periodic functions or periodic measures extended to the full line. Subscripts on a kernel indicate the periodization when needed. Set
\[
 b_0=\pi/\gamma,\qquad r_0(x)=\frac{b_0}{2\pi}\operatorname{sech}(b_0 x),
 \quad \rho=\sum_{j\in\mathbb Z}r_0(\cdot+jP),\quad
 f=\sum_{j\in\mathbb Z}r_0(\cdot+jT),\quad K=a_{2\gamma}.
\]
Here \(b_0\) is a rapidity scale, unrelated to a magnetic field. The line identity
\[
                 (1+K*)r_0=a_\gamma                                  \tag{23}
\]
also holds after either periodization. To verify it, take \(\widehat u(p)=\int e^{ipx}u(x)\,dx\). For \(0<\alpha<2\pi\),
\[
 \widehat a_\alpha(p)=\frac{\sinh((\pi-\alpha)p/2)}{\sinh(\pi p/2)},
 \qquad \widehat r_0(p)=\frac1{2\cosh(\gamma p/2)} .
\]
Indeed in the first integral shift by \(i\pi\), enclosing poles at \(i\alpha/2,i(\pi-\alpha/2)\). The two residues times \(2\pi i\) sum to \(e^{-p\alpha/2}-e^{-p(\pi-\alpha/2)}\), and the multiplier on the integral is \(1-e^{-p\pi}\). At \(\alpha=\pi\) the kernel is zero. For the second shift by \(i\gamma\), enclosing just \(i\gamma/2\) with residue times \(2\pi i\) equal to \(e^{-p\gamma/2}\), and multiplier \(1+e^{-p\gamma}\). The vertical sides vanish by exponential decay, and the values at zero follow by continuity. The transform of (23) is now the addition law for hyperbolic sines.

Let \(\mu\) be the sum of unit point masses at all the roots repeated with period \(T\). Write
\[
 \sigma=Z'=N a_{\gamma,P}-K*\mu,\qquad H_c=N\rho,\qquad
 \sigma-H_c=-K*(\mu-H_c).                                             \tag{24}
\]
A density in a convolution with a measure denotes that density times Lebesgue measure. The lifted consecutive roots have unit \(\sigma\)-mass between them by (18), even across the cut.

For \(\gamma\ge\pi/2\), \(K\le0\), so \(\sigma>0\) everywhere. The Jacobian of (18) in the root variables is
\[
 J_{ij}=\sigma(x_i)\delta_{ij}+a_{2\gamma,T}(x_i-x_j).                \tag{25}
\]
Its quadratic form is
\(N\sum_i a_{\gamma,P}(x_i)y_i^2-\tfrac12\sum_{i,j}a_{2\gamma,T}(x_i-x_j)(y_i-y_j)^2>0\)
for nonzero real \(y\). Hence the ordered solution continues on this side. More explicitly, at any putative interior endpoint the points have a convergent subsequence in the closed period interval. Distinct levels cannot collide, and the endpoints have \(Z=\pm m/2\) by oddness and the increment, different from all our levels. The nonsingular Jacobian at the limit continues the branch by local uniqueness. Symmetry is preserved by uniqueness under reversed order and negation. The same compactness argument applies below once strict positivity at the roots has been obtained.

### 7.1. The positive resolvent on the other side

For \(0<\gamma<\pi/2\) we use only even rings, so \(T=P\). The transform of \(K\) is nonnegative. The convolution resolvent \(R_c\) with transform \(\widehat K/(1+\widehat K)\) satisfies
\[
 \widehat R_c(p)=\widehat r_0(p)
   \frac{\sinh((\pi-2\gamma)p/2)}{\sinh((\pi-\gamma)p/2)},\qquad
 r_c=\int R_c=\frac{\pi-2\gamma}{2(\pi-\gamma)}\le\tfrac12,\qquad
 R_c(0)\le\frac{\log 2}{\pi\gamma}.                                  \tag{26}
\]
The second transform factor is that of \(\lambda a_{\lambda\gamma}(\lambda x)\), \(\lambda=\pi/(\pi-\gamma)\). Both kernels are nonnegative, even and decreasing for \(x\ge0\). Their convolution has the same properties by writing each as an integral of indicators of centered intervals and using the overlap length. For \(p\ge0\) the second factor is at most \(e^{-\gamma p/2}\), by writing the two sines in exponentials. Inversion at zero bounds \(R_c(0)\) by \(\pi^{-1}\int_0^\infty dp/(1+e^{\gamma p})\), as stated. We have
\[
                       \sigma=H_c+R_c*(\sigma-\mu),                  \tag{27}
\]
by convolving (24) and using \(R_c+K*R_c=K\). The matrix of periodized \(K\) in (25) is positive semidefinite. Its quadratic form is \(T^{-1}\sum_{l\in\mathbb Z}\widehat K(2\pi l/T)|\sum_j y_j e^{2\pi i l x_j/T}|^2\) by unfolding. The coefficients decay exponentially. Thus positivity of \(\sigma\) at the roots suffices for continuation.

### 7.2. Positivity between the extreme roots

Let \(q_b=x_m\ge0\), \(I=[-q_b,q_b]\) and \(G_b=(q_b,T-q_b)\), repeated by translation on the lift when indicated. The \(m=1\) convention has \(I=\{0\}\). Suppose \(\sigma\ge0\) on \(I\). We prove a strict improvement. Every interior gap has unit mass. The outer gap \(G_b\) has signed mass one.

First, on each gap replace \(\sigma\) by a nonnegative density of mass one by dividing its positive part by its positive mass. Call the periodic result \(\nu\). Then \(\sigma\ge\nu-\sigma_-\), with \(\sigma_-=\max(-\sigma,0)\). A primitive of \(\nu-\mu\) between two neighboring roots rises from \(-1/2\) to \(1/2\) and jumps down by one. Its supremum norm is at most \(1/2\). Integration by parts and \(\|R_c'\|_1=2R_c(0)\) give \(R_c*(\nu-\mu)\ge-R_c(0)\). Equation (27) thus gives
\[
 \|\sigma_-\|_\infty\le R_c(0)/(1-r_c),\qquad
 \sigma\ge H_c-R_c(0)/(1-r_c).                                      \tag{28}
\]

For \(x\in G_b\), every translate of the interior block lies on one side of \(x\). In each such block pair each interior gap with its nearer endpoint. No root is used twice, and \(R_c\) at the nearer endpoint bounds the integral on that gap from above by nonnegativity and unit mass. Dropping the remaining negative point terms gives from (27)
\[
             \sigma|_{G_b}\le H_c|_{G_b}+\mathcal R(\sigma|_{G_b}),
\]
where \(\mathcal R\) is convolution with the periodized \(R_c\) restricted to the outer gap, zero extending the input on the rest of the period. Its positive kernel has both row and column integrals at most \(r_c\). Iteration and the convergent geometric series give
\[
                 1=\int_{G_b}\sigma\le (1-r_c)^{-1}\int_{G_b} H_c.    \tag{29}
\]
This step allows a signed density on the outer gap. The translates of the gap in the line integral avoid \((-q_b,q_b)\), so
\[
 \int_{G_b}H_c\le 2N\int_{q_b}^\infty r_0(x)\,dx
                \le N\gamma r_0(q_b).
\]
The last inequality follows from
\(\operatorname{sech}(a+t)\le\operatorname{sech}(a)\operatorname{sech}(t)\)
for \(a,t\ge0\) and \(\int_0^\infty\operatorname{sech}(t)dt=\pi/2\), by the substitution \(e^{-t}\). Combining (26) to (29) gives on \(I\)
\[
 \sigma\ge \frac1\gamma\left(1-r_c-\frac{\log2}{\pi(1-r_c)}\right)
 \ge \frac1\gamma\left(\frac12-\frac{2\log2}{\pi}\right)>0.          \tag{30}
\]
For example \(\log2<7/10\) by the first four nonconstant terms of the exponential series, and \(\pi>3\). Starting at the free point, a first zero on \(I\) is excluded by (30). The compactness and Jacobian argument after (25) now proves continuation for every \(0<\gamma<\pi/2\).

To finish the analytic identification, at fixed \(N\) continue locally from the unique free solution for each \(P\). The solutions just constructed vary real analytically in the two parameters. Indeed cover each compact continuation path at fixed \(P\) by finitely many overlapping implicit-function neighborhoods. Nearby vertical paths start at the same free branch and follow the same local solutions by uniqueness. The parameter domain on each required side is connected. By Section 6 the difference between \(F_N\) and (20) has every Taylor coefficient in \(\gamma-\pi/2\) zero along an open interval of large \(P\). Hence its mixed Taylor coefficients vanish there too. Real analytic continuation proves equality everywhere on the required domain. One can see this by following overlapping power-series balls, since at a limiting interior point of an open set of vanishing all derivatives still vanish.

## 8. The energy error and the repulsive estimates

Define the staircase \(S_c\) to take the value \(I_j+1/2\) between \(x_j\) and the next root, increasing by \(m\) per period. Use midpoint values at the jumps. Write
\[
        D_c=S_c-Z,\quad D_c'=\mu-\sigma,\qquad
        (1+K*)(\mu-H_c)=D_c'.                                       \tag{31}
\]
Both \(S_c\) and \(Z\) are odd, and \(D_c\) is periodic. Derivatives of staircases here just include their point masses. Equations (20), (23) and (31), and integration by parts around the circle give
\[
 \begin{aligned}
 \sum_j a_{\gamma,T}(x_j)-\int_T a_{\gamma,T} H_c
      &=\int_T f D_c'=-\int_T f'D_c,\\
 F_N-Ne&=2\pi\int_T f'D_c,\qquad
 e=c_0-2\pi\int_P a_{\gamma,P}\rho.
 \end{aligned} \tag{32}
\]
Here \(\int_T\) means integration over one period of length \(T\). The kernel is even, and \(\int_T a_{\gamma,T}\rho=\int_P a_{\gamma,P}\rho\) by unfolding against the \(P\)-periodic function. This is the same bulk number on the two different circles.

Between consecutive roots in a region of positivity, \(D_c\) equals the following sawtooth evaluated at \(Z-I_1\),
\[
                      \chi(t)=1/2-\{t\}                              \tag{33}
\]
away from integers, with value 0 at integers. Braces denote the fractional part. For the repulsive sign it suffices to use this on \(I\). To bound \(D_c\) in the outer gap, repeat the pairing leading to (29), now assigning each interior gap to its farther endpoint. The gap integral is at least the kernel at that endpoint. In each block the remaining root is one of the two extreme roots. Consequently on \(G_b\)
\[
   \sigma_-\le (R_c)_T(x-q_b)+(R_c)_T(x+q_b)+\mathcal R\sigma_- ,
\]
with \((R_c)_T\) denoting the periodization. Integration yields
\(\int_{G_b}\sigma_-\le 2r_c/(1-r_c)\le2\).
A partial integral across a signed gap of mass one therefore lies in \([-2,3]\), so \(|D_c|\le5/2\) everywhere. In particular (27) gives
\[
 \sigma=H_c-R_c'*D_c,\quad
 |\sigma-H_c|\le 5 R_c(0)\le 2/\gamma,\qquad
 \int_{G_b}H_c\le1+5r_c\le7/2.                                      \tag{34}
\]
For the mass estimate integrate the derivative of \(R_c*D_c\) and use its endpoint bounds. Derivatives of \(r_0\) of orders one, two and three have absolute values bounded respectively by \(b_0 r_0,b_0^2 r_0,5b_0^3r_0\), by differentiating the hyperbolic secant. These estimates pass to positive sums of translates. By (26) the second convolution factor in \(R_c\) has mass at most one. Using \(\int r_0=1/2\) thus gives
\[
 |\sigma'|\le b_0 H_c+\tfrac54 b_0^2,\qquad
 |\sigma''|\le b_0^2 H_c+\tfrac{25}{4} b_0^3 .                         \tag{35}
\]

## 9. A discrepancy bound for the attractive sign

Here \(\pi/2\le\gamma<\pi\), \(\delta=\pi-\gamma\), \(1<b_0\le2\), and \(U_c=-K=a_{2\delta}\ge0\) has mass \(1-2\delta/\pi\). We include \(\gamma=\pi/2\) with zero kernel. We have \(|D_c|\le1/2\) and (33) globally. Define the continuum primitive \(V_c(x)=\int_0^x H_c(y)dy\). Equation (24) and oddness fix the constant of integration in
\[
                     Z-V_c=U_c*(S_c-V_c).                           \tag{36}
\]
The differences are periodic since the increments agree.

Let \(d_*\) be the largest of the root displacements \(I_j-V_c(x_j)\), repeated on the lift. Symmetry makes the minimum \(-d_*\). Compare \(S_c(y)\) with the staircase having jumps at \(V_c(y)+d_*=I_j\) and the same levels on either side. Each comparison jump occurs no later than the corresponding true jump. Thus
\[
        S_c(y)\le V_c(y)+d_*+\chi(V_c(y)+d_*-I_1)
\]
away from the jumps. At a maximizing root \(x\), (36) gives
\[
 \frac{2\delta}{\pi}d_*\le
      \int_{\mathbb R} U_c(w)\chi\big(V_c(x+w)-V_c(x)\big)\,dw .       \tag{37}
\]
We bound the absolute value of the integral by \(25\delta/\pi\), uniformly in the central density, period and number of nodes.

For \(a>0\) set \(L_a(w)=a/[\pi(w^2+a^2)]\). We have
\[
 U_c(w)=\frac{\sin\delta\cos\delta}{\pi(\sinh^2 w+\sin^2\delta)}
       \le L_\delta(w),\qquad \|L_\delta-U_c\|_1=2\delta/\pi .
\]
For the inequality use \(\sinh^2 w\ge w^2\), \(\sin\delta\cos\delta\le\delta\) and \(\delta\cos\delta\le\sin\delta\), the last by differentiation. This replacement costs at most \(\delta/\pi\) in (37).

Put \(u=b_0 w\), \(a=b_0\delta\) and
\[
        s(u)=\int_0^u\frac{\rho(x+t/b_0)}{\rho(x)}dt .
\]
The argument of \(\chi\) becomes \(H_c(x)s(u)/b_0\). The map \(s\) is increasing onto the line. Since \(|\rho'|\le b_0\rho\), \(|\rho''|\le b_0^2\rho\), we have
\[
 e^{-|u|}\le s'(u)\le e^{|u|},\qquad |s''(u)|,|s'''(u)|\le e^{|u|}.
\]
The needed elementary estimate is
\[
           \int_{\mathbb R}|L_a(u)-L_a(s(u))s'(u)|du\le24 a/\pi.     \tag{38}
\]
To check it, on \(|u|\le1/2\) use \(e^{1/2}<5/3\), \(|s(u)|\ge (3/5)|u|\), \(|s'-1|\le2|u|\). Write \(m_u=s(u)/u\). Then \(|m_u-1|\le(5/6)|u|\), and
\[
 |2m_u-1-s'(u)|\le(5/18)u^2.
\]
Indeed the error of the endpoint average of \(s'\) relative to its interval average is bounded by \(u^2\sup|s'''|/12\), from integrating the linear interpolation error bounded by \(\sup|s'''|\,|t(u-t)|/2\). Therefore
\[
 |s(u)^2-u^2s'(u)|
  \le u^2\big((m_u-1)^2+|2m_u-1-s'(u)|\big)\le u^4.
\]
This cancellation removes the term which would produce a logarithm. On the central interval the integral in (38) is at most
\[
 \frac{3a}{\pi}\int_{-1/2}^{1/2}
         \frac{u^4+2|u|a^2}{(u^2+a^2)^2}\,du\le9a/\pi .
\]
On this interval the first integrand is at most one. The integral of the second over the whole line is two. On the exterior, the first kernel costs at most \(4a/\pi\), and after changing variables the second at most \(2a/[(3/10)\pi]\). This proves (38).

After replacing the kernel by \(L_a(s(u))s'(u)\) the integral is zero by oddness of \(\chi\) about a jump and evenness of \(L_a\). The replacement costs at most \(12 b_0\delta/\pi\), proving the claimed estimate in (37). Consequently \(d_*\le25/2\), and on each interval between jumps the continuum primitive is increasing, so
\[
 \|S_c-V_c\|_\infty\le13,\qquad
 |\sigma-H_c|\le13\|U_c'\|_1=26U_c(0)\le9/\delta .                  \tag{39}
\]
Here \(U_c(0)=\cot(\delta)/\pi\) and \(\delta\cot\delta\le1\).

For derivatives we use positivity of the original expression
\(\sigma=N a_{\gamma,P}+U_c*\mu\).
For a nonzero line kernel with denominator \(D(x)=\cosh(2x)-\cos\alpha\), \(\alpha=\gamma\) or \(2\delta\), we have
\[
     |D'/D|\le\pi/\delta,\qquad D''/D\le\pi^2/\delta^2.
\]
When \(\cos\alpha\le0\) use 2 and 4. Otherwise \(\alpha=2\delta<\pi/2\), the first ratio is at most \(2/\sin(2\delta)\) by squaring and completing a square in \(\cosh(2x)\), and the second at most \(4/(1-\cos(2\delta))\). Use \(\sin t\ge 2t/\pi\) on \([0,\pi/2]\). Differentiating the reciprocal denominator and summing the positive terms gives
\[
             |\sigma'|\le\pi\sigma/\delta,\qquad
             |\sigma''|\le3\pi^2\sigma/\delta^2 .                    \tag{40}
\]

## 10. Uniform quadrature on either circle

We now bound \(\int_T f'D_c\) in (32). The factor \(f\) need not equal \(\rho\) on the doubled circle, but \(0<f\le\rho\) there. Thus
\[
 |f'|\le b_0 H_c/N,\qquad |f''|\le b_0^2 H_c/N,\qquad
 |f'''|\le 5 b_0^3 H_c/N .
\]
On \(H_c\ge20/\delta\), (34), (35), (39), (40) imply
\[
   \sigma\ge H_c/2,\qquad |\sigma'|\le8\sigma/\delta,\qquad
                        |\sigma''|\le50\sigma/\delta^2 .             \tag{41}
\]
For example the repulsive ratios, after multiplying by \(\delta,\delta^2\), are at most \(2\pi(1+5\pi/80)<8\) and \(2\pi^2(1+25\pi/80)<50\), since \(b_0\delta\le\pi\).

On each cell \(|x|\le P/2\) centered at a multiple of \(P\) in local coordinates, set
\[
 L_c(x)=\frac{N b_0}{2\pi}\,
       \frac{e^{-b_0|x|}+e^{-b_0(P-|x|)}}{1-e^{-b_0 P}},\qquad
       u_c=20/\delta .
\]
Summing the exponentials gives \(L_c\le H_c\le2L_c\) by
\(e^{-|t|}\le\operatorname{sech} t\le2 e^{-|t|}\).
On each half-cell \(L_c\) is a constant times \(\cosh(b_0(P/2-|x|))\). The set \(L_c\ge u_c\) is a single central interval per cell, possibly empty or full. In each cell,
\[
 \int_{L_c<u_c} H_c\le4u_c/b_0,\qquad
 \int_{L_c\ge u_c}\frac{dx}{H_c}\le4/(b_0 u_c).                       \tag{42}
\]
For the first, integrate twice the hyperbolic cosine on each half from the minimum to the cutoff, using \(\sinh y\le\cosh y\). For the second, starting at the lower end \(y_0\ge0\) in the hyperbolic cosine variable on the retained part, use \(\cosh(y_0+t)\ge\cosh(y_0)e^t/2\) and integrate. The same bounds include a whole half-cell on either side of the cutoff.

In the attractive case retain these central intervals on at most two cells. In the repulsive case there is one cell, and we further intersect the interval with \(I\). The cost of all discarded portions in absolute value in \(\int_T f'D_c\) is at most
\[
                              80/(N\delta).                           \tag{43}
\]
Indeed outside the superlevel sets use \(|D_c|\le1/2\) wherever (33) applies, and (42), for at most \(2u_c/N\) per cell. Charge the entire repulsive outer gap separately by (34), at most \((5/2)(7/2)b_0/N\). With one cell this gives at most \((40+35\pi/4)/(N\delta)<80/(N\delta)\). Points at endpoints have zero integral.

On a retained interval put \(y=Z-I_1\), so \(y'=\sigma\). Two continuous periodic primitives with period one, on \(0\le t\le1\), are
\[
       A_1(t)=t(1-t)/2-1/12,\qquad A_2(t)=t(1-t)(2t-1)/12.
\]
Their derivatives are \(\chi,A_1\) away from the integer joins and their absolute values are bounded by \(1/12,1/48\). With \(G_1=f'/\sigma\), \(G_2=G_1'/\sigma\), integrate by parts twice to get
\[
       \int f'D_c=[G_1 A_1(y)-G_2 A_2(y)]_{\rm ends}
                            +\int G_2' A_2(y).
\]
The primitives are continuous, so the internal root endpoints cancel. Directly from (41),
\[
 |G_1|\le2\pi/(N\delta),\qquad
 |G_2|\le \frac{4b_0(\pi+8)}{N H_c\delta}\le8/(N\delta).
\]
In detail,
\[
 G_2'=\frac{f'''}{\sigma^2}
       -\frac{3 f''\sigma'}{\sigma^3}
       -\frac{f'\sigma''}{\sigma^3}
       +\frac{3 f'(\sigma')^2}{\sigma^4}.
\]
Its absolute value is bounded by
\[
 \frac{4b_0}{N H_c\delta^2}
   \big(5\pi^2+24\pi+50+3\cdot 8^2\big)
       \le\frac{1500 b_0}{N H_c\delta^2}.
\]
There are at most four endpoints, contributing less than \(3/(N\delta)\) together. By (42) the integrals contribute at most
\(1500\cdot8/(20\cdot48 N\delta)=12.5/(N\delta)\).
Adding (43) yields
\[
                    \left|\int_T f'D_c\right|\le100/(N\delta).
\]
Equations (32) and (7) to (9) give (4).

## 11. Doubling and boundary cases

For even \(N\) or negative product, the sign comparisons in Section 1 and (4) give
\[
 E_{2N}-2E_N\le F_{2N}-2F_N
       \le \frac{200\pi M}{N}(1/2+2).
\]
For nonnegative product and odd \(N\ge3\), (3) instead gives
\[
 E_{2N}-2E_N\le F_{2N}-F_{N-1}-F_{N+1}
     \le\frac{200\pi M}{N}\left(\frac12+\frac{2N^2}{N^2-1}\right)
     \le \frac{550\pi M}{N}.
\]
This includes frustrated signs. It is an upper bound on the signed difference. In particular, there is no assertion that an odd frustrated ring has exponentially small absolute error relative to its bulk energy. For the antiferromagnetic Ising bond \(J ZZ\), \(J>0\), an odd ring costs \(2J\) above \(-NJ\) and the signed doubling difference is \(-4J\). The positive part vanishes.

All boundary triples follow by taking limits at fixed size. The variational formula gives \(|E_N(h)-E_N(\tilde h)|\le N\|h-\tilde h\|\), and \(M\) is continuous. One may take limits inside the same sign class for nonzero product. At zero product one can also approach from negative product, so the smaller constant extends there. No exchange of the size and coupling limits is required. The result is invariant under a positive rescaling and under the given gauge. This completes (1).

## 12. Finite-size bound on the axial quadratic plane

[proved] For the bond
\[
 h=J_xXX+J_yYY+J_zZZ+D(XY-YX)+\tfrac{b_z}{2}(ZI+IZ)                 \tag{44}
\]
at \(J_z=0\), with all four remaining coefficients arbitrary, one has
\[
           N(E_{2N}-2E_N)_+\le (\pi^2/4+2\pi) M .                  \tag{45}
\]
If \(D=0\) the constant is \(\pi^2/4\). This concerns finite rings with the physical parity projection.

Write \(t_h=J_x+J_y\), \(\Delta_p=J_x-J_y\) and
\[
 R_h=\max(|t_h|,|\Delta_p|,2|D|)\le M .
\]
Indeed the two flip matrix elements have magnitudes \(|t_h+2iD|,|\Delta_p|\). They are unchanged by any gauge term and each bounds the operator norm from below after optimal scalar centering.

For clarity, in the down-spin occupation basis define \(c_j^\dagger\) to insert an occupied site with sign \((-1)^{\sum_{i<j} n_i}\), giving zero on an occupied site. Its adjoint removes it with the same sign. Interchanging insertions or removals at distinct sites changes the sign once, and at one site the two orders add to the identity for an insertion and a removal. These are the canonical fermion relations. On a fixed parity \(p=(-1)^{\sum n_i}\) the Hamiltonian is the restriction of
\[
 \sum_j \big[(t_h+2iD)c_{j+1}^\dagger c_j+
       \Delta_p c_j^\dagger c_{j+1}^\dagger+\text{adjoints}
       +b_z(1-2n_j)\big],\qquad c_{N+1}=-p c_1.                     \tag{46}
\]
This follows on the two flipped bits by the two amplitudes above. Interior signs cancel in the stated order. At the seam a hop passes the other occupied sites, producing \((-1)^{\sum n_i-1}\), and the ordered creation at \(N,1\) passes the old occupied sites and the newly inserted site 1, giving the same sign. The multiplier \(-p\) cancels it. The argument counts the oriented sum also for two sites.

Put \(c_j=N^{-1/2}\sum_k e^{ikj}c_k\) with \(e^{ikN}=-p\). Orthogonality preserves the relations. The number coefficient is \(2(t_h\cos k-b_z)+4D\sin k\), and the pair creation on \(k,-k\) has coefficient \(2i\Delta_p\sin k\) by combining the two orders. Center each number at \(1/2\), which supplies the constant in (46) since the sums of sine and cosine vanish. Define
\[
 u(k)=\sqrt{(t_h\cos k-b_z)^2+\Delta_p^2\sin^2 k},\qquad
 w(k)=|2D\sin k|,\qquad F(k)=\max(u(k),w(k)).
\]
The two-mode even block has diagonal \(\pm2(t_h\cos k-b_z)\) with the stated pairing, and eigenvalues \(\pm2u(k)\). The two odd states have energies \(\pm 4D\sin k\). A self-paired mode at 0 or \(\pi\) has minimum \(-u(k)\). The unconstrained minimum is thus \(-\sum_k F(k)\) on either grid, by independent occupation of the pairs. Their even operator terms commute across disjoint pairs. For the grid of a minimizing physical sector this is a lower bound on \(E_N\).

Use the even physical sector on \(2N\), with antiperiodic grid and no self-paired modes. If the minimizing pair choices give even parity, no cost is required. A tie allows a free adjustment. Otherwise at least one pair has \(w>u\). Since \(w(0)=0\), there is a zero of \(u-w\) on \([0,\pi]\). Both functions are Lipschitz with constant \(R_h\), by the norm of the derivative of the two-component vector for \(u\), and the scalar derivative for \(w\). A positive grid point within \(\pi/(2N)\) of the zero exists. Switching that pair changes parity and costs at most \(2|u-w|\le2\pi R_h/N\). At \(D=0\) one can choose all pairs even.

For either short grid the long grid consists of \(k\pm\pi/(2N)\) for each short point. The function \(F\) is the maximum of
\[
    a(t_h\cos k-b_z)+b\Delta_p\sin k\quad(a^2+b^2\le1),\qquad
                              \pm 2D\sin k .
\]
Each sinusoidal part has amplitude at most \(R_h\). Using a maximizing function at \(k\) also as a lower bound at \(k\pm s\) gives
\(2F(k)-F(k-s)-F(k+s)\le2R_h(1-\cos s)\le R_h s^2\).
Sum over \(N\) points with \(s=\pi/(2N)\) and add the parity cost. This proves (45).

## 13. Interacting bonds in two explicit regions

[proved] The following two sufficient conditions are independent. Write \(\mathrm e=\exp(1)\).

1. In the general nine-parameter bond in the question, rotate the field so its on-site term has eigenvalues \(-B_h,B_h\), \(B_h=|\boldsymbol b|>0\), in this order. Let \(v_h\) be the maximum absolute column sum of the remaining two-site interaction in this product basis after removing the constant and the telescoping term. If
   \[
                              v_h\le B_h/(4\mathrm e),
   \]
   then \(N(E_{2N}-2E_N)_+\le(9/2)M\) for every \(N\ge2\). Any choice of transverse axes satisfying this condition works. In particular it suffices that the sum of absolute Pauli-product coefficients of the two-spin part in that basis obey the same bound.
2. In (44) suppose \(J_x\ne0\) and
   \[
          v_I=|J_y|+|J_z|+|b_z|+2|D|\le |J_x|/(6\mathrm e).          \tag{47}
   \]
   Then \(N(E_{2N}-2E_N)_+\le12M\) for every \(N\ge2\). The axes can be relabeled. This includes interacting chains with both DM and field nonzero and either sign of the dominant exchange.

### 13.1. A finite-volume expansion

We prove the estimate needed in both cases. Use a product basis on a ring of \(N\ge R_s\) spins with vacuum \(|0\rangle\) and occupation projectors \(n_j\). Up to a constant per site consider
\[
         H(\lambda)=g_s\sum_j n_j+\lambda\sum_j V_j,\qquad
         g_s>0,\quad R_s=2\text{ or }3.
\]
There is one block \(V_j\) per site supported on a specified interval of \(R_s\) consecutive sites, Hermitian with maximum absolute column sum at most \(v_s\). The blocks are translates, or translates up to a common conjugation by a product of on-site \(Z\)'s after a one-site shift. Thus some signed translation carries each \(V_j\) to \(V_{j+1}\), fixes the vacuum and sends each creation operator to the shifted one times a sign. The only nontrivial signed case below is described explicitly in Section 13.3. Assume
\[
                           v_s\le g_s/(4\mathrm e R_s).              \tag{48}
\]
Use the induced column norm \(\|L\|_1=\max_j\sum_i |L_{ij}|\), which is submultiplicative by the triangle inequality. For subsets \(S\) let \(C_S\) be the product of spin raising operators \(|1\rangle\langle 0|\) on \(S\), and \(|S\rangle=C_S|0\rangle\). All these creations commute, even for overlapping sets, where the product vanishes. Put
\[
 X_t=\sum_{S\ne\varnothing}t_S C_S,\quad
 \|t\|_w=N^{-1}\sum_{S\ne\varnothing}|S|\,|t_S|,\quad
 X_{t,j}=\sum_{S\cap\operatorname{block}(j)\ne\varnothing}t_S C_S .
\]
Work on the subspace where \(X_t\) is invariant under the signed translation. Then \(\sum_{S\ni i}|t_S|=\|t\|_w\) for every site, by invariance in modulus and summing over sites. Thus \(\|X_{t,j}\|_1\le R_s\|t\|_w\), including for differences of two invariant inputs.

Conjugating by \(\exp X_t\) gives
\[
 e^{-X_t}H(\lambda)e^{X_t}
 =g_s\sum n_j+g_s\sum_S |S|t_S C_S+
             \lambda\sum_j B_j(t),\qquad B_j(t)=e^{-X_{t,j}}V_j e^{X_{t,j}} .
\]
Indeed \([\sum n_j,C_S]=|S|C_S\), higher commutators vanish, and creations disjoint from the indicated block commute through \(V_j\). The transformed vacuum is an eigenvector if
\[
 t_S=\mathcal F(t)_S=
       -\frac{\lambda}{g_s |S|}\sum_j\langle S|B_j(t)|0\rangle,
                          \qquad S\ne\varnothing .                   \tag{49}
\]
This map preserves the invariant subspace. On the ball \(\|t\|_w\le1/(2R_s)\),
\[
 \|B_j(t)\|_1\le\mathrm e v_s,\qquad
 \|\mathcal F(t)\|_w\le |\lambda|\mathrm e v_s/g_s,\qquad
 \operatorname{Lip}(\mathcal F)\le 2R_s |\lambda|\mathrm e v_s/g_s.
\]
For the last inequality differentiate on the segment between two inputs. The exponent derivatives commute with the exponents, giving a commutator with norm at most twice the product of the norms. For the last two inequalities sum the absolute vacuum column entries before summing over \(j\). Under (48) the ball is preserved and the last bound is strictly below one for \(|\lambda|<2\). Iteration from zero converges by a geometric series uniformly on each compact subdisk. The resulting \(t\) is analytic there. The eigenvalue per site \(e_N(\lambda)\) has
\[
      e_N(\lambda)=\frac{\lambda}{N}\sum_j\langle0|B_j(t)|0\rangle,
      \qquad |e_N(\lambda)/\lambda|\le\mathrm e v_s .                 \tag{50}
\]

This is the actual bottom at \(\lambda=1\). In the transformed matrix subtract \(N e_N\) and pass to the quotient by the vacuum. On the column \(|S\rangle\) the result before quotienting is
\[
       g_s|S|\,|S\rangle+
       \lambda\sum_{j:\operatorname{block}(j)\cap S\ne\varnothing}
          e^{-X_{t,j}}[V_j,C_S]e^{X_{t,j}}|0\rangle .
\]
This follows by commuting \(C_S\) past the transformed matrix acting on the vacuum. The error column has norm at most \(2|\lambda|R_s\mathrm e v_s |S|\). At \(\lambda=1\), if a quotient eigenvalue \(z\) were nonpositive, it would be real by similarity to a Hermitian matrix and block triangularity. For an eigenvector with components \(u_S\), moving the diagonal to one side and summing absolute values would give
\(g_s\sum |S||u_S|\le (g_s/2)\sum |S||u_S|\),
which is impossible. Hence the bottom is simple. If every \(V_j\) preserves occupation parity, the iteration (49) only creates even sets by induction, so this bottom lies in the even sector.

### 13.2. Which Taylor coefficients are common

The coefficients of \(e_N(\lambda)\) of order \(k\ge1\) have modulus at most \(\mathrm e v_s 2^{1-k}\) by applying the Cauchy estimate to (50) on radii tending up to 2. In the two applications, the coefficients per site are independent of circumference and seam through
\[
                          k_0=\left\lfloor\frac{N-1}{R_s-1}\right\rfloor .    \tag{51}
\]
We detail why. All root terms in the site average (50) are equal by the signed translation. Fix the root block. Expand the two exponentials in each \(B_j\) and recursively substitute (49) in each amplitude. Each use of (49) or the root in (50) contributes one power of \(\lambda\) and one interval. Each child amplitude has output set meeting its parent's interval, because only \(X_{t,j}\) occurs. The output set of a subtree is contained in the union of its intervals, since all other sites remain in their input vacuum. The same statements hold at the leaves, where there is just one block. This is a finite recursion for a coefficient of positive order since every child has strictly smaller order. The factorials, operator orders, denominators \(|S|\), and restrictions on overlaps are all fixed by the rooted expansion.

Thus the union is connected, and after lifting to the line its span in lattice steps is at most \(k(R_s-1)\). More explicitly, start at the fixed root interval and successively add intersecting intervals from this connected collection. Lift each newly added interval at a shared site. At each step the enlarged span is at most the sum of the interval spans used so far. When this is less than \(N\), distinct sites on the lifted union cannot agree modulo \(N\). Any other shared sites therefore match in this lift as well. The lift is unique with the root fixed, and conversely each such rooted line term projects without additional identifications. In the signed case in Section 13.3 all edge signs occurring in a lift can be removed by on-site \(Z\)'s on that line segment. This leaves a scalar term unchanged. Indeed under such conjugation every output set supplies its sign \(\prod_{i\in S}\epsilon_i\), canceled by that of the same creation at its parent, and the final output is empty. This proves (51).

In particular for two unrestricted bottoms at sizes \(N,2N\), with any allowed seams, the difference per site at \(\lambda=1\) is at most \(4\mathrm e v_s 2^{-k_0}\), since the sum of the coefficient bounds past \(k_0\) is \(2\mathrm e v_s 2^{-k_0}\) for each. The same upper bound on the signed difference holds if the small-ring physical restriction can only raise its energy and the big-ring restriction contains an unrestricted bottom for at least one seam. Consequently whenever \(g_s\le2M\),
\[
          \frac{N(E_{2N}-2E_N)}{M}
           \le \frac{8\mathrm e v_s}{M}N^2 2^{-k_0}
           \le \frac4{R_s}N^2 2^{-k_0}.                             \tag{52}
\]
For \(R_s=2\), \(N^2 2^{1-N}\) is at most \(9/4\), by comparing successive terms at and beyond 3 and checking 2. For \(R_s=3\), \(N^2 2^{-\lfloor(N-1)/2\rfloor}\le9\) at \(N\ge3\). At fixed exponent the even member is larger, and the even sequence at \(N=2j\) has successive ratio \((1+1/j)^2/2\), largest value of the sequence at \(j=3\).

### 13.3. Applying the expansion

For the general bond with strong field take \(g_s=2B_h\), \(R_s=2\), \(v_s=v_h\), ignoring the constant \(-B_h\) per site. The two uniform product states parallel and antiparallel to the field differ in bond expectation by \(2B_h\) for every gauge. Thus \(M\ge B_h\). The hypotheses of (48) to (52) hold directly, proving part 1.

For (47) take \(N\ge3\) and work in the \(X\) eigenbasis with signs \(s_j\). Fix the eigenvalue \(p=\pm1\) of \(\prod_j Z_j\), which flips all these signs and commutes with (44). Put \(a_I=-\operatorname{sign}(J_x)\). The wall spins have diagonal signs
\[
               z_j=a_I s_j s_{j+1},\qquad \prod z_j=a_I^N.
\]
Each allowed configuration has two preimages related by overall negation. Choose the one with \(s_1=1\), forming \((|s\rangle+p|-s\rangle)/\sqrt2\). These vectors are an orthonormal basis of the fixed sector. Write \(Z_j^w,X_j^w\) for Pauli matrices on the wall spins. In this representation
\[
 X_j X_{j+1}=a_I Z_j^w,\quad
 Z_j=F_j=\epsilon_j X_{j-1}^w X_j^w,\qquad
 \epsilon_1=p,\quad \epsilon_j=1\ (j\ne1).
\]
Flipping site 1 interchanges the two choices of representative, giving the indicated sign. Since \(Y=-iZX\), the remaining block is
\[
 V_j=J_z F_j F_{j+1}-a_I J_y F_jF_{j+1}Z_j^w
         -i a_I D(F_{j+1}-F_j)Z_j^w+b_z F_j.                         \tag{53}
\]
In particular the imaginary term is Hermitian since each single \(F\) shown there anticommutes with \(Z_j^w\). This formula extends to the full wall Hilbert space and preserves \(\prod Z_j^w\). The dominant term is \(-|J_x|\sum_j Z_j^w\), so \(g_s=2|J_x|\). The range is three and the column norm is at most \(v_I\) by the triangle inequality for signed permutations. The coefficient of \(XX\) in the original bond is unchanged by the gauge, and
\(|\operatorname{Tr}(XX h')|/4\le\|h'\|\)
after optimal scalar centering, hence \(M\ge|J_x|\).

Conjugation by on-site wall \(Z\)'s sends \(\epsilon_j\) to \(d_{j-1}d_j\epsilon_j\) for signs \(d_j\). Thus any patterns of the same product are related by solving for the signs around the ring. In particular a translated seam is related by this conjugation, giving the signed translation used above. On a lifted line segment all signs on its edges can be made positive recursively, since each \(F_j\) uses just the edge from \(j-1\) to \(j\). This verifies the local assertion used in Section 13.2.

On the doubled ring the required wall parity is always even, which contains the unrestricted vacuum branch for each \(p\). On the short ring sector restriction can only raise the unrestricted minimum. Take the physical short-ring minimizing \(p\) in the comparison and any doubled-ring \(p\). Equations (48) and (52) prove part 2 for \(N\ge3\). For \(N=2\) use the following general estimate. Cutting one seam on each of two rings and reconnecting them changes two terms, with difference of operator norm at most \(4M\) after gauge optimization. The two ring Hamiltonians and the joined Hamiltonian have identical total scalar shifts and no telescoping part. Thus \(N(E_{2N}-2E_N)\le4NM\), sufficient at 2.

The proof of (52) is perturbative only in the stated ratios. The estimates hold at the physical parameters and at every circumference, with no fitted convergence length.

## 14. Exponential estimate whenever one XYZ magnitude is strictly largest

[proved] There is also an exponential estimate in the interior \(A>B>|C|\). It only concerns the positive part on a ring with arbitrary signs. Use the parameters \(P,\gamma\) of Section 2 and set
\[
      r_{\min}=\frac{b_0}{2\pi}\operatorname{sech}(b_0P/2),\qquad
      q_n=\exp(-\pi\delta n r_{\min}/4).
\]
For \((N-1)\delta r_{\min}\ge512\),
\[
        \frac{N(E_{2N}-2E_N)_+}{M}\le
                        6\pi N\frac{q_{N-1}}{1-q_{N-1}}.              \tag{54}
\]
The uniform estimate (1) does not require this size condition.

In the units (9), take a length \(n\) on which (4) was proved, with \(n\delta r_{\min}\ge512\). Use \(H_c=n\rho\) and the corresponding counting data. The nearest term of the periodization gives \(\rho\ge r_{\min}\). Let \(V_c(x)=\int_0^x H_c\) as in Section 9. At either sign
\[
       \|S_c-V_c\|_\infty\le13,\qquad
       \sigma=H_c-K'*(S_c-V_c).
\]
For the repulsive sign use \(S_c-V_c=D_c-R_c*D_c\) by (34) and oddness, giving even the bound \((1+r_c)5/2\). The second identity is (24) integrated by parts.

For \(z=x+iy\), \(|y|\le\delta/4\), one has \(|b_0 y|\le\pi/4\). The real part of \(\operatorname{sech}(b_0 z)\) is at least \(\cos(b_0 y)\operatorname{sech}(b_0 x)\) by multiplying by the conjugate denominator. Its modulus is at most \(\sqrt2\operatorname{sech}(b_0 x)\), and \(|\tanh(b_0 z)|\le1\) since \(\sin^2(b_0 y)\le\cos^2(b_0 y)\). Thus \(\operatorname{Re}H_c(z)\ge H_c(x)/\sqrt2\), \(|f'(z)|\le2b_0 f(x)\).

Unless \(K=0\), its denominator is proportional to \(\sinh(z+i\delta)\sinh(z-i\delta)\). Both \(|\sin(\delta\pm y)|\) are at least \((3/4)\sin\delta\), by concavity for the smaller angle and \(\sin(\delta+|y|)\ge\sin(\delta-|y|)\). Since \(|\sinh(x+it)|^2=\sinh^2 x+\sin^2t\) and \(|\coth(x+it)|\le1/|\sin t|\), we get
\[
  |K(x+iy)|\le(16/9)|K(x)|,\qquad
  |K'(x+iy)|\le\frac{4\pi}{3\delta}\frac{16}{9}|K(x)|
                    \le\frac8\delta |K(x)|.
\]
Here \(\sin\delta\ge 2\delta/\pi\). The convolution thus extends analytically to this strip, with \(\|K\|_1\le1\) on the line. It follows that
\[
      \operatorname{Re}\sigma(x+iy)\ge H_c(x)/\sqrt2-104/\delta
                                        \ge H_c(x)/2 .
\]
In particular (33) holds globally, even through the outer gap. Extend \(Z\) by integrating its analytic derivative in the strip. At the top edge \(\operatorname{Im}Z\ge n\delta r_{\min}/8\), and at the bottom edge it is at most the negative of this.

To bound (32), replace \(\chi(t)\) by
\(\sum_{k\ge1}a^k\sin(2\pi kt)/(\pi k)\), \(0<a<1\).
This is \(-\arg(1-ae^{2\pi i t})/\pi\), bounded by \(1/2\) and tending to the stated sawtooth, including the midpoint values. For each positive exponential in the sine move the contour up by \(i\delta/4\), and for each negative one move it down by the same amount. The vertical sides cancel by the integer increment of \(Z\), which extends analytically. Each shifted exponential has modulus at most \(q_n^k\), and the shifted integral of \(|f'|\) is at most \(b_0\) since \(\int_T f=1/2\). Passing to the limit under the bounded integrand yields
\[
                    |F_n-ne|\le 2 b_0\frac{q_n}{1-q_n}.
\]
In the two comparisons of Section 11 there are three errors counting multiplicity, all at lengths at least \(N-1\). Use \(b_0/M\le\pi\) in the chosen units and rescale to obtain (54). This proof uses no external assertion about a gap or about exponential clustering.

### A rate in the original couplings

[proved] If \(A>B>0\), including \(B=|C|\), define
\[
 \tau(A,B)=\frac{1}{2\sinh\!\left(\dfrac{\pi^2}
            {4\operatorname{arctanh}\sqrt{(A-B)/(A+B)}}\right)}.
\]
For all signs and \((N-1)\tau(A,B)\ge512\),
\[
           \frac{N(E_{2N}-2E_N)_+}{M}
            \le \frac{6\pi N}{\exp(\pi(N-1)\tau(A,B)/4)-1}.          \tag{55}
\]
At \(A>B=0\) the chain is Ising up to a uniform rotation. The positive part is zero, since the even ground energy attains the bond lower bound on every edge.

To prove (55) first take the strict chamber. By (5), \(r(z+iP)=1/r(z)\), and \(r(\bar z)=\overline{r(z)}\). Thus \(|r|=1\) on both lines \(\operatorname{Im}z=\pm P/2\). There are no poles between these lines. The maximum modulus principle and periodicity of the modulus give \(|r|\le1\) throughout the closed strip. Indeed a larger maximum in one compact period cell would be an interior maximum in the infinite strip. Now
\[
             \left|\frac{r(z)}{\tanh(\pi z/(2P))}\right|\le1
             \quad (|\operatorname{Im}z|\le P/2).
\]
The apparent singularity at the origin is removable, the horizontal boundary modulus is one, and on vertical sides going to infinity the denominator tends in modulus to one uniformly. Apply the maximum modulus principle on finite rectangles and take their limit. Evaluating at \(\delta\) and using (9) gives
\[
 \sqrt{(A-B)/(A+B)}\le\tanh(\pi\delta/(2P)),\qquad
   \frac{\pi P}{2\delta}\le
      d_0=\frac{\pi^2}{4\operatorname{arctanh}\sqrt{(A-B)/(A+B)}} .
\]

Instead of the single nearest image used in (54), keep the whole exponential lower sum of Section 10. Its minimum occurs halfway between consecutive centers. Thus, with \(v=\delta/\gamma\in(0,1]\),
\[
 \delta\rho(x)\ge
 \frac{\delta}{2\gamma\sinh(\pi P/(2\gamma))}
     \ge \frac{v}{2\sinh(vd_0)}
     \ge \frac{1}{2\sinh d_0}=\tau(A,B).
\]
The last inequality is convexity of \(\sinh\) on the positive half-line with value zero at zero. The proof of (54) works with any positive lower bound on \(\delta\rho\) in place of \(\delta r_{\min}\), so this gives (55). Finally take \(|C|\) to \(B\) at fixed \(A,B,N\). The condition and the bound are unchanged, and both energies are continuous. This also shows that the estimate is uniform in the smallest magnitude.

## 15. Scope of the extensions

[proved] For (44) the half-spread is already minimized in the displayed gauge. Average a gauge perturbation first by conjugation with \(Z\otimes Z\), which leaves only a telescoping \(Z\) component. Then average with swap composed with complex conjugation, which fixes (44) and reverses that component. Convexity and invariance of the extreme eigenvalues under these transformations prove the assertion. Thus \(M\) is half the range of
\[
       J_z\pm\sqrt{b_z^2+(J_x-J_y)^2},\qquad
       -J_z\pm\sqrt{(J_x+J_y)^2+4D^2}.
\]
These are the eigenvalues of the even and odd two-site parity blocks.

There are three limitations of the methods above.

The rotation that removes the phase of the hopping in (46) generally changes the pair term in the bulk. In spin notation let \(S_j^-=|\downarrow\rangle\langle\uparrow|\) and send it to \(e^{ij\phi}S_j^-\). Then the hopping \(S_{j+1}^- S_j^+\) acquires \(e^{i\phi}\) and the pair \(S_j^- S_{j+1}^-\) acquires \(e^{i(2j+1)\phi}\). To make hopping real when \(D\ne0\) requires \(\phi\notin\pi\mathbb Z\). When \(J_x\ne J_y\) the pair phase then depends on the site, even away from the seam. More generally, keeping the transformed hopping uniform requires the successive angle differences to be constant modulo \(2\pi\), giving this same constraint. This is why a pure boundary twist for arbitrary axial DM does not follow. Other transformations are not excluded.

A uniform field cannot in general be added as a scalar shift of a conserved charge sector. For example
\([\sum_i Z_i,S_j^-S_{j+1}^-]=-4S_j^-S_{j+1}^-\),
so \(\sum_i Z_i\) fails to commute with the pair term at \(J_x\ne J_y\). Adding \(J_z ZZ\) to the quadratic calculation introduces \(4J_z n_j n_{j+1}\) in addition to constants and one-site terms. Neither the paired momentum minimization nor the scalar projection of Section 4 supplies an equation for the resulting general field problem.

Finally a norm-only perturbation \(\|h-\tilde h\|\le\varepsilon\) yields
\[
 \left|N(E_{2N}-2E_N)(h)-N(E_{2N}-2E_N)(\tilde h)\right|
                          \le4N^2\varepsilon .
\]
This suffices for a window shrinking as \(N^{-2}\), with no uniform conclusion from that estimate at fixed perturbation. The volume-independent series argument avoids this loss under (48). With the ball radius \(1/(2R_s)\) in (49), the contraction estimate guarantees a disk of radius \(g_s/(2\mathrm e R_s v_s)\) when \(v_s>0\). At or below radius one it gives no summable tail at the physical coupling. The estimate (48) selects a radius of at least two for the explicit constants. These limitations leave the unrestricted field, DM and general qubit questions open here.

## 16. Standard mathematical inputs

For clarity the non-elementary spin-chain identities used here were derived in the proof. The following are the standard mathematical results used, with the forms needed here and references.

* For a finite-dimensional Hermitian matrix there is an orthonormal eigenbasis with real eigenvalues. The minimum and maximum of the quadratic form on unit vectors are the least and greatest eigenvalues, with equality only on the corresponding eigenspaces. This follows by expanding in that basis. See Horn and Johnson, Matrix Analysis, second edition, Chapter 4. For a finite complex inner product or for square-integrable functions on the same measure space the squared modulus of the inner product is at most the product of squared norms, by minimizing the norm squared of a linear combination. For the Gibbs expansion the functions are square integrable by the series estimate in Section 1. For the inner product inequality see also Folland, Real Analysis, second edition, Chapter 5.
* A holomorphic function on a neighborhood of a closed disk has a Taylor series on its interior, with coefficient of degree \(k\) bounded by the maximum modulus on the circle divided by the radius to power \(k\). A locally uniform limit of holomorphic functions on an open set is holomorphic. A holomorphic function attaining an interior maximum of its modulus on a connected open set is constant there. A bounded entire function is constant, and a holomorphic function on a connected domain vanishing on a set with a limit point in the domain is identically zero. A meromorphic function on a neighborhood of a closed rectangle with no boundary poles has counterclockwise integral equal to \(2\pi i\) times the sum of interior residues. Applied to a logarithmic derivative with no boundary zeros or poles, this counts interior zeros minus poles with multiplicity. See Ahlfors, Complex Analysis, third edition, Chapters 4 and 5. The contours here either avoid poles by construction or use a translated period cell. Analyticity in several variables on small polydisks follows by the same circle formula iterated in the coordinates.
* For a real analytic finite-dimensional square system \(F(x,y)=0\) with \(F(x_0,y_0)=0\) and invertible derivative in \(y\) there, a unique nearby analytic solution \(y(x)\) exists. See Krantz and Parks, The Implicit Function Theorem, the analytic implicit function theorem. One direct proof is to complexify the convergent power series locally, set \(J=F_y(x_0,y_0)\), and iterate \(y\mapsto y-J^{-1}F(x,y)\). The derivative in \(y\) vanishes at the center, so on a sufficiently small closed ball it has norm at most \(1/2\) for all nearby parameters. Shrinking the parameter neighborhood also makes the first step from the center at most half the radius. The ball is invariant, successive differences decrease geometrically, and the locally uniform analytic limit is the unique fixed point. Real data preserve reality. The same proof works directly with holomorphic data. The eigenprojections used in Section 6 are in simple fixed-parity sectors, and the counting Jacobians are checked in (25) to (30).
* For a smooth rapidly decreasing function on the line, with all derivatives rapidly decreasing, the transform used in Section 7 is inverted by \((2\pi)^{-1}\int e^{-ipx}\widehat f(p)dp\). Convolution of two such functions transforms to the product. Smooth periodic functions with two continuous derivatives equal their absolutely convergent Fourier series. See Stein and Shakarchi, Fourier Analysis, An Introduction, Chapters 2 and 5. The line kernels used with these statements are Gaussian or have exponential decay with all derivatives at every fixed interior parameter. Periodizations converge with derivatives. Products, convolutions with periodic measures and changes of integration order here are absolutely convergent on one period or have an integrable line kernel against a bounded periodic function. Equivalently use Fubini's theorem for an absolutely integrable function on a product of two sigma-finite measure spaces, and for bounded pointwise limits on a finite interval the dominated convergence theorem (measurable functions bounded in modulus by a common integrable function). See Folland, Real Analysis, second edition, Chapter 2.
