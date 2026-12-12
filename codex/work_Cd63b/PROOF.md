# Cd63b. A finite-ring estimate for the attractive XXZ chain

## 1. [proved] Result and method

Write \(c=-\Delta=\cos\eta\), \(s=\sin\eta\), with
\(\pi/4\le\eta\le\pi/2\), and \(J=\sqrt{J_\perp^2+D^2}>0\). Put
\[
 b(c)=
 \begin{cases}
 7/5,&0\le c\le 1/3,\\
 3/2,&1/3<c\le 1/\sqrt2 .
 \end{cases}
\]
For every integer \(L\ge2\) and every field and hopping phase in the question,
\[
 \boxed{\quad Q_L \le 2\pi s\, b(c)+2L\tan\frac{\pi}{4L}
       \le 2\sqrt2\,\pi+4(\sqrt2-1)<11 .\quad}                 \tag{1}
\]
The sector statement uses the zero-field, negative-real-hopping Hamiltonian
\[
 H_N^0=-J\sum_{x=1}^N
 \big(S_x^x S_{x+1}^x+S_x^y S_{x+1}^y+cS_x^z S_{x+1}^z\big)
\]
and its lowest energy \(F_N(m)\) at \(m\) down spins. The spin matrices are
\(\sigma^\mu/2\). Site labels are periodic, with both oriented bonds included
when \(N=2\). For all \(0\le n\le L\),
\[
 \boxed{\quad L\,|F_{2L}(2n)-2F_L(n)|\le \pi J s\, b(c)
                  \le\sqrt2\,\pi J .\quad}                   \tag{2}
\]

The starting point is the level splitting in the supplied
[Cd62 proof](_Cd62_PROOF.md). I give the finite Bethe argument below so
that the identification of the eigenvalue and all normalizations can be
checked here. The new step is to sum the excess in the kernel inequality
over the rapidities on one side of a cut. At a rapidity the integral of
the counting density to its right is fixed by its level. The same integral
bounds the exponential distances to all the rapidities on its left.
Together these two facts bound the positive excess near the cut. The
estimate applies along the entire split, including at coincident levels.

The main proof is in §§2 to 8. Section 9 gives checks and the sector
exclusion bound used in the numerical test. The appendix gives a second
energy argument and an estimate against the fixed-filling bulk energy.
No numerical estimate enters (1) or (2).

### Mathematical inputs

Here are the finite-dimensional theorems used, in the forms needed.

1. For a finite Hermitian matrix there is an orthonormal eigenbasis with
   real eigenvalues. The minimum and maximum of the Rayleigh quotient
   over nonzero vectors are the extremal eigenvalues. More generally the
   \(k\)-th eigenvalue in increasing order, counting multiplicities, is
   the minimum over \(k\)-dimensional complex subspaces of the maximum
   Rayleigh quotient there. See Horn and Johnson, Matrix Analysis, 2nd ed.,
   §§2.5 and 4.2. In particular changing a matrix by an operator of norm
   \(\varepsilon\) changes each ordered eigenvalue by at most
   \(\varepsilon\), by applying the formula in both directions.
2. For a real symmetric finite matrix with nonpositive off-diagonal entries
   and connected graph of strictly negative off-diagonal entries, the
   lowest eigenvalue is simple and has a strictly positive eigenvector.
   Any strictly positive eigenvector belongs to that eigenvalue. This is
   the symmetric Perron–Frobenius theorem applied after a scalar shift of
   the negative matrix, see Horn and Johnson, §8.4. A direct proof is
   given in §2.
3. If \(G\) is real analytic on an open subset of
   \(\mathbb R^k\times\mathbb R^m\), with values in \(\mathbb R^m\),
   \(G(a,b)=0\), and the derivative in the last \(m\) variables is
   invertible there, the solutions near \((a,b)\) form the graph of a
   unique real analytic map near \(a\). See Krantz and Parks, A Primer
   of Real Analytic Functions, 2nd ed., §2.3, the real analytic implicit
   function theorem. The one-variable identity property used below follows
   from Taylor expansion. For a real analytic function on a connected open
   interval, the set where all derivatives vanish is closed by continuity
   and open by convergence of the Taylor series. Vanishing on an open
   subinterval therefore implies vanishing throughout.

The integrations below can be performed on finite intervals with
ordinary calculus, then extended by limits. I spell out the convergence
where the domains are infinite.

## 2. [proved] The sector energy

### Counting equations

By spin reversal \(F_N(m)=F_N(N-m)\). Use \(1\le m\le N/2\) for now.
Introduce
\[
 \begin{aligned}
 p(x)&=2\arctan\big(\tan(\eta/2)\tanh x\big),&
 \theta(x)&=2\arctan\big(\cot\eta\,\tanh x\big),\\
 a(x)&=\frac{p'(x)}{2\pi}=\frac{s}{\pi(\cosh 2x+c)},&
 T(x)&=\frac{\theta'(x)}{2\pi}
       =\frac{\lambda}{\cosh 2x+d},\\
 d&=-\cos 2\eta=1-2c^2,&
 \lambda&=\frac{\sin 2\eta}{\pi}=\frac{2cs}{\pi}.
 \end{aligned}                                                  \tag{3}
\]
Both angles are odd, with upper limits \(\eta,\pi-2\eta\).
Thus \(a>0\), \(T\ge0\), \(0\le d\le1\), and
\(q:=\int_{\mathbb R}T=1-2\eta/\pi\in[0,1/2]\).
Set
\[
 f_i(y)=\frac{p(y_i)}{2\pi}
         +\frac{1}{2\pi N}\sum_{\ell=1}^m\theta(y_i-y_\ell),
 \qquad
 t_i^*=\frac{i-(m+1)/2}{N},\quad 1\le i\le m.
\]
We need \(f(y)=t\) for increasing levels (ties allowed) symmetric about
zero with
\[
 \sum_{i=m-r+1}^{m} t_i\le \frac{r(m-r)}{2N},\qquad 1\le r\le m . \tag{4}
\]
The centered levels \(t^*\) attain equality.

There is a unique finite real solution for each such \(t\). To see it,
let \(P,\Theta\) be the primitives starting at zero of \(p/(2\pi)\)
and \(\theta/(2\pi)\). Minimize
\[
 \sum_i P(y_i)+\frac1N\sum_{i<j}\Theta(y_i-y_j)-\sum_i t_i y_i.
\]
Its gradient is \(f-t\), with symmetric Jacobian for \(f\) given by
\[
 (G u)_i=a(y_i)u_i+\frac1N\sum_j T(y_i-y_j)(u_i-u_j).           \tag{5}
\]
The quadratic form is \(\sum_i a(y_i)u_i^2+
 (2N)^{-1}\sum_{ij}T(y_i-y_j)(u_i-u_j)^2>0\) for real \(u\ne0\).

For coercivity put \(\alpha=\eta/(2\pi)=(1-q)/4\). The two primitives
differ from \(\alpha |x|,(q/2)|x|\), respectively, by bounded functions
because the angles approach their limits exponentially. In this
piecewise linear comparison, sort \(y\) in increasing order. This can
only lower the potential, since swapping an inverted pair cannot decrease
\(\sum_i t_i y_i\) and leaves the other terms unchanged. At a positive
height with \(r\) entries above it, the contribution per unit height is
at least
\[
 \alpha r+\frac{q}{2N}r(m-r)-\frac{r(m-r)}{2N}
   =\alpha r\left(1-\frac{2(m-r)}N\right)>0
\]
when \(r\ge1\). Indeed the pair term counts the \(r(m-r)\) pairs across
the height. Negative heights give the same estimate with the entries
below the height, by symmetry of \(t\). Integrating over heights gives
at least the smallest of these positive coefficients times
\(\max_i|y_i|\), up to a bounded error. The minimum is attained in a
compact ball. Positive definiteness gives strict convexity and uniqueness.

For fixed roots the scalar counting function obtained by replacing
\(y_i\) by \(x\) in the first argument of each term is strictly
increasing. Hence root ordering and ties agree with the levels.
Reflection and uniqueness give \(y_i=-y_{m+1-i}\). Equation (5) and
analyticity give local analytic dependence on the levels and \(\eta\),
including at \(\eta=\pi/2\), where the formulas extend to an open
neighborhood. Uniqueness joins the local solutions along our paths.

### The actual ground eigenvalue

At \(t=t^*\) we claim
\[
 F_N(m)=-NJc/4+\sum_i\epsilon(y_i),\qquad
 \epsilon(x)=J(c-\cos p(x))=-\pi J s\,a(x).                    \tag{6}
\]
Indeed, with \(u=\tan(\eta/2)\tanh x\),
\(\cos p(x)=(1-u^2)/(1+u^2)\). Thus
\(\cos p(x)-c=(1-c)(1-\tanh^2 x)/(1+u^2)=s^2/(\cosh 2x+c)\).
Use ordered occupied sites \(z_1<\cdots<z_m\) and write
\[
 \psi(z)=\sum_{\sigma\in S_m} A_\sigma
  \exp\left(i\sum_{\ell=1}^m p(y_{\sigma(\ell)}) z_\ell\right).
\]
Each oriented bond contributes \(-J/2\) for exchanging opposite spins.
Relative to the all-up diagonal \(-NJc/4\), each unlike bond costs
\(Jc/2\). Thus the diagonal increment is \(Jcm\) minus \(Jc\) per
occupied pair on an oriented bond. The free equation with diagonal
increment \(Jcm\) and both hops per particle has the energy on the
right of (6), since the two shifts multiply a plane wave by
\(e^{ip}+e^{-ip}=2\cos p\) in their sum. On a bond \(z,z+1\)
occupied at both ends, removing two
hops and subtracting \(Jc\) from the diagonal requires
\[
 \psi(\ldots,z,z,\ldots)+\psi(\ldots,z+1,z+1,\ldots)
       =2c\,\psi(\ldots,z,z+1,\ldots).
\]
Each occupied bond gives its own correction, so this accounts for
longer strings of adjacent particles too.

For adjacent momenta associated to \(u,v\) let
\(A=e^{ip(u)},\,B_1=e^{ip(v)}\). Grouping the two orders in the last
equation, the coefficients \(C_{uv},C_{vu}\) of the two orders obey
\((1+AB_1-2cB_1)C_{uv}+(1+AB_1-2cA)C_{vu}=0\). The multiplier is
\[
 -\frac{1+AB_1-2cB_1}{1+AB_1-2cA}=-e^{i\theta(u-v)} .
\]
In fact writing \(a_0=\tan(\eta/2)\tanh u,\ b_0=\tan(\eta/2)\tanh v\)
gives \(A=(1+ia_0)/(1-ia_0)\) and likewise for \(B_1\).
After multiplication by the common denominator and division by two,
the numerator and denominator inside the ratio are
\[
  (1-c)(1-\tanh u\tanh v)\ \mathbin{\pm}\ i c(a_0-b_0).
\]
The real part is positive, and the ratio of the positive-sign imaginary
part to it is \(\cot\eta\,\tanh(u-v)\). The exchanges are consistent
because they are scalar factors with inverse under reversal. Equivalently
take the product of the factors for the inversions from the identity
order, with \(A_{\rm id}=1\).

Cyclically moving the first coordinate to the last and adding \(N\)
must leave the value unchanged. A momentum at \(y_i\) thereby passes
each other momentum once and contributes its plane-wave phase. This
requires
\[
 e^{iNp(y_i)}=(-1)^{m-1}\exp\left(-i\sum_j\theta(y_i-y_j)\right),
\]
which follows by exponentiating \(2\pi i N f_i=2\pi i N t_i^*\).
Cyclicity gives the same
matching equation across the seam. At \(N=2,m=1\) the two free hops
have the same target and add, in agreement with the two bonds. Thus
wherever \(\psi\ne0\), (6) gives a periodic eigenvalue.

At \(\eta=\pi/2\) the coefficients are alternating signs and the
momenta are \(2\pi t_i^*\). The determinant factors into
\(\prod_\ell e^{-\pi i(m-1)z_\ell/N}\) times the Vandermonde in
\(e^{2\pi i z_\ell/N}\). The latter product formula follows by factoring
each difference of variables from the alternating polynomial and
matching the leading coefficient. Writing out the differences cancels
the site phases and leaves
\((2i)^{m(m-1)/2}\prod_{k<\ell}\sin(\pi(z_\ell-z_k)/N)\).
One global phase makes all entries positive.

Adjacent particle-hole exchanges connect the configuration graph.
One can sort all the particles using just the bonds of an open path.
The nonzero off-diagonal entries are negative for all
\(\eta\). To see the Perron–Frobenius conclusion directly, take
entrywise absolute values of a ground vector. This cannot increase its
Rayleigh quotient, so the resulting nonnegative vector is a ground
vector. If it vanished at one entry the eigenvector equation would
force every neighbor to vanish and then the whole graph. Two independent
ground vectors would give a nonzero linear combination with a zero entry,
contradicting the same argument. A strictly positive eigenvector has
nonzero overlap with the positive ground vector, so has its eigenvalue.

The Bethe vector stays nonzero near \(\pi/2\). The characteristic
polynomial of the sector matrix evaluated at the right side of (6)
is real analytic on the connected open interval and vanishes near
\(\pi/2\). It vanishes throughout, and continuity covers the endpoints.
This bypasses any possible isolated zeros of the vector. The equality
with the ground eigenvalue is closed by continuity and open relative
to the interval by simplicity and continuity of the ordered eigenvalues.
It holds at the free endpoint and therefore everywhere. The case
\(m=0\) has the empty sum in (6). This proves the only Bethe
identification used in the proof.

## 3. [proved] Splitting the levels and the variation needed

Take \(1\le n\le L/2\), \(N=2L,\ m=2n\), and \(0\le h\le1\).
On the larger ring use the levels
\[
 t_{2i-1}=\frac{i-(n+1)/2}{L}-\frac{h}{4L},\qquad
 t_{2i}=\frac{i-(n+1)/2}{L}+\frac{h}{4L}
       \qquad (1\le i\le n).                                   \tag{7}
\]
At \(h=1\) they are the centered levels. Decreasing \(h\) preserves
ordering and symmetry. A sum over the largest \(r\) levels contains
whole pairs and possibly one upper member, hence cannot increase.
This proves (4) along the split. At \(h=0\) the solution duplicates
each old root, since the doubled sum in \(f\) has twice the denominator.

Call the expression on the right of (6) along this path \(\mathcal E(h)\).
Its endpoints are \(2F_L(n)\) and \(F_{2L}(2n)\). Only these endpoints
need the physical energy formula, with duplication at the first one.
Let \(v_i=(G^{-1}\epsilon')_i\) where the input vector has entries
\(\epsilon'(y_i)\). Differentiating the counting equations gives
\(G\,dy/dh=dt/dh\). Symmetry of \(G\) gives
\[
 \mathcal E'(h)=\frac{1}{4L}\sum_{i=1}^n(v_{2i}-v_{2i-1}).       \tag{8}
\]

Fix the split parameter. Define
\[
 \begin{split}
 w(x)&=\epsilon'(x)/a(x)=2\pi J\sin p(x),\qquad
 k(x,y)=T(x-y)/a(x),\quad \bar k(x)=N^{-1}\sum_j k(x,y_j),\\
 v(x)&=\frac{w(x)+N^{-1}\sum_j k(x,y_j)v_j}{1+\bar k(x)} .
 \end{split}                                                    \tag{9}
\]
Equation (5) gives \(v(y_j)=v_j\), including ties. At a largest sample
\(v_i\), the equation \(w(y_i)=v_i+N^{-1}\sum_j k(y_i,y_j)(v_i-v_j)\)
bounds \(v_i\) from above by \(w(y_i)\). The smallest sample has the
opposite bound. The weighted average in (9) therefore satisfies
\[
 |v(x)|\le 2\pi Js,\qquad \operatorname{Var}(w)=4\pi Js,         \tag{10}
\]
since \(p\) runs increasingly from \(-\eta\) to \(\eta\).
Here variation on the line is the integral of the absolute derivative.
For fixed finite root data all functions in (9) are smooth, with finite
limits and integrable derivatives. Indeed as functions of \(e^{2x}\)
they are rational with removable limits at zero and infinity.
For \(w\) use \(\sin p=2\tan(p/2)/(1+\tan^2(p/2))\).

For the remainder of the proof set
\[
 \ell=\begin{cases}9/4,&0\le c\le1/3,\\2,&1/3<c\le1/\sqrt2.\end{cases}
\]
The variation estimate we will prove is
\[
 \left(1-\frac1\ell\right)\operatorname{Var}(v)\le4\pi Js.       \tag{11}
\]
To see why it suffices, write \(V_\pm=\int_{\mathbb R}\max(\pm v',0)\).
Their sum is the variation and their difference is \(v(+\infty)-v(-\infty)\).
By (10) and (11),
\[
 \max(V_+,V_-)\le 2\pi Js\left(1+\frac{\ell}{\ell-1}\right).
\]
The intervals \([y_{2i-1},y_{2i}]\) have disjoint interiors. The sum
in (8) lies between \(-V_-\) and \(V_+\), as it integrates \(v'\)
on their union. Integrating (8) over \(h\) now gives (2), since
\((1+\ell/(\ell-1))/2=b(c)\). For \(c\le1/3\), \(7/5<\sqrt2\).
For \(c>1/3\), \(s\le2\sqrt2/3\). The empty sector has zero defect
and spin reversal handles \(n>L/2\).

## 4. [proved] A sufficient averaged kernel inequality

Differentiating (9) after clearing its denominator gives
\[
 (1+\bar k(x))v'(x)
   =w'(x)+\frac1N\sum_j \partial_x k(x,y_j)\,[v_j-v(x)] .
\]
Take absolute values and use
\(|v(y)-v(x)|\le\int_{\min(x,y)}^{\max(x,y)} |v'(z)|\,dz\).
At a cut \(z\) different from the roots, the resulting coefficient of
\(|v'(z)|\) on the right is
\[
 I(z)=\frac1N\sum_{y_j<z}\int_z^\infty|\partial_x k(x,y_j)|\,dx+
      \frac1N\sum_{y_j>z}\int_{-\infty}^z|\partial_x k(x,y_j)|\,dx .
\]
This change of integration order just partitions into triangles
\(y_j\le z\le x\) and \(x\le z\le y_j\). The integrands are bounded
in integral by the product of the variations of \(v\) and \(k(\cdot,y_j)\).
Thus
\[
 \int_{\mathbb R}(1+\bar k)|v'|
      \le \operatorname{Var}(w)+\int_{\mathbb R} I |v'| .
\]
It suffices to prove \(I(z)-\bar k(z)\le1/\ell\).

For \(x\ge y\) put \(r=e^{-2(x-y)}\), and define
\[
 D_0(r)=1+2dr+r^2,\qquad H(r)=1-\frac{2}{D_0(r)}.
\]
Then
\[
 k(x,y)=2c\,\frac{e^{2y}+2cr+e^{-2y}r^2}{D_0(r)}.              \tag{12}
\]
As \(x\) increases the first summand increases and the other two
decrease, allowing equality. Indeed \(1/D_0\) decreases in \(r\),
while the derivatives of \(r/D_0\) and \(r^2/D_0\) have numerators
\(1-r^2\) and \(2r+2dr^2\). The first summand tends to \(2ce^{2y}\),
the other two to zero. Summing their separate variations and
subtracting their values at \(z\ge y\) gives
\[
 \int_z^\infty|\partial_x k(x,y)|\,dx-k(z,y)
       \le 2c e^{2y} H(e^{-2(z-y)}).
\]
The right hand side can be positive. Define the sum including all
multiplicities,
\[
 R(z)=\frac{2c}{N}\sum_{y_j\le z}e^{2y_j} H(e^{-2(z-y_j)}).
\]
Reflection of the kernel and the roots gives
\(I(z)-\bar k(z)\le R(z)+R(-z)\) off the roots. Our main estimate is
\[
 \boxed{\qquad R(z)\le \frac{1}{\ell(1+c e^{-2z})}
                   \quad (z\in\mathbb R).\qquad}                \tag{13}
\]
The proof is in §§5 to 7.

Given (13), it suffices by symmetry to take \(z\ge0\) off the roots.
The sum for \(R(-z)\) has at most \(m/2\le N/4\) terms by symmetry.
Since \(H(r)\le H(1)=d/(1+d)\le1/2\) on \([0,1]\),
\(R(-z)\le c e^{-2z}/4\). With \(X=c e^{-2z}\) we get
\[
 I(z)-\bar k(z)
 \le\frac{1}{\ell(1+X)}+\frac X4\le\frac1\ell .
\]
The last inequality uses \(\ell(1+X)\le4\), since \(X\le c\) and
\(\ell=9/4\) only for \(c\le1/3\). The excluded cuts form a finite
set. Subtraction under the integral proves (11) once (13) is established.
For \(c=0\) one already has \(T=k=0\), \(v=w\), and (13) is immediate.

## 5. [proved] Tails of the counting function and the paired sum

Use \(c>0\) until the end of §7. For the roots in (7) let
\[
 \sigma(x)=a(x)+\frac1N\sum_i T(x-y_i),\qquad
 U(x)=\int_x^\infty\sigma(u)\,du .
\]
Thus \(\sigma\) is the derivative of the scalar counting function and
\(U\) its integral to the right. For \(b\ge0\) the logarithmic
derivative of \(1/(\cosh 2x+b)\) is
\(-2\sinh(2x)/(\cosh 2x+b)\ge-2\). The sign \(d\ge0\) in (3) is
important here. Thus
\(\sigma(x+t)\ge e^{-2t}\sigma(x)\) for \(t\ge0\), implying
\(U(x)\ge\sigma(x)/2\). It follows that
\((e^{2x}U(x))'=e^{2x}(2U(x)-\sigma(x))\ge0\), or
\[
 e^{2(y-x)}\le\frac{U(x)}{U(y)}\qquad(y\le x).                 \tag{14}
\]

Number the roots from the right, \(Y_j=y_{m-j}\), \(0\le j<m\).
Set \(\rho_j=N U(Y_j)\), \(a_*=(1-q)(N-2m)/4\ge0\), and
\(\beta=1-h/2\in[1/2,1]\). The upper limit of the counting function
is \((1-q)/4+qm/(2N)\), and its value at \(Y_j\) is \(t_{m-j}\).
Subtracting (7) gives
\[
 \rho_{2p}=a_*+2p+\beta,\qquad
 \rho_{2p+1}=a_*+2p+2-\beta.                                   \tag{15}
\]
Both formulas hold at \(h=0\) as well.

We will use the following bound. For an index \(j\), let
\(\rho=\rho_j,\ A=a_*+j\) and
\[
 S_j=\sum_{k=j}^{m-1}(\rho/\rho_k)^2 .
\]
Then
\[
 S_j\le
 \begin{cases}
  \rho+3\beta/2,& j\ \text{even},\\
  3\rho/2,& j\ \text{odd}.
 \end{cases}                                                    \tag{16}
\]
For the proof put \(g(u)=(\rho/u)^2\) for \(u>0\).
Each complete pair in (15) is centered at \(p_0=a_*+2p+1\)
with offsets \(\pm(1-\beta)\). Since \(g'\) is increasing,
\(g(p_0-v)+g(p_0+v)\) is nondecreasing for \(0\le v\le1/2\).
Its value at \(1/2\) is bounded by \(\int_{p_0-1}^{p_0+1} g(u)\,du\)
when \(p_0>1\), by bounding each midpoint by its unit-interval
average. This last bound follows by adding \(g\) at equal displacements
to either side of a midpoint and using convexity. We use it for pairs
strictly after the current one, whose intervals abut.

If \(j\) is even, keep its pair explicitly and integrate the others
starting at \(A+2\), extending the last integral to infinity. Thus
\[
 S_j\le 1+\frac{(A+\beta)^2}{(A+2-\beta)^2}
             +\frac{(A+\beta)^2}{A+2},\qquad \rho=A+\beta .
\]
For fixed \(A\) the right side is convex in \(\beta\), since
\((A+\beta)/(A+2-\beta)\) is nonnegative, increasing and convex.
The proposed bound is affine, so check the two endpoints.
At \(\beta=1\) the right side is
\(2+\rho^2/(\rho+1)=\rho+1+1/(\rho+1)\le\rho+3/2\).
At \(\beta=1/2\) it is
\[
 1+\frac{\rho^2}{(\rho+1)^2}+\frac{\rho^2}{\rho+3/2}
 \le 1+\frac{\rho^2}{\rho+1/2}\le\rho+\frac34 .
\]
The first inequality follows from
\((\rho+1)^2\ge(\rho+1/2)(\rho+3/2)\), the second from \(\rho\ge1/2\).

If \(j\) is odd, only its own term remains from that pair. The next
integral starts at \(A+1\), giving
\[
 S_j\le1+\frac{\rho^2}{A+1},\qquad \rho=A+1-\beta,\quad A\ge1.
\]
At \(A=1\) the bound \(1+\rho^2/2\le3\rho/2\) holds because
\(1\le\rho\le3/2\). At fixed \(\beta\) the derivative of
\(1+\rho^2/(A+1)\) in \(A\) is \(1-\beta^2/(A+1)^2\le1\).
This proves (16).

In particular any constant \(C\) with
\[
 0\le C\le\min\left\{\frac25,\frac{2(1-q)}3\right\}
 \quad\text{satisfies}\quad C S_j\le \rho_j-qj .                \tag{17}
\]
For even \(j\), \(CS_j\le (2/5)A+\beta\le A-qj+\beta\), since
\(q\le1/2\) and \(A\ge j\). For odd \(j\), \(CS_j\le(1-q)\rho_j\)
and \(\rho_j\ge j\).

## 6. [proved] The scalar inequality

For \(x\ge0\) put \(r=e^{-2x}\) and
\(B_T(x)=\int_x^\infty T(u)\,du\). We need
\[
 \boxed{\qquad \ell\lambda r H(r)+B_T(x)\le C r^2,\qquad
 C=\lambda\left(\frac{33+25d}{32}+\frac{\ell-2}{2}\right),
 \qquad}                                                       \tag{18}
\]
with \(C\) satisfying (17). The integral follows by changing variables
from \(u\) to \(e^{-2u}\),
\[
 B_T(x)=\lambda\int_0^r\frac{dv}{1+2dv+v^2}
          \le\frac{\lambda r}{1+dr}.
\]
Here \(1+2dv+v^2\ge(1+dv)^2\). Put \(t=1/r\ge1\). After dividing
the left side of (18) by \(\lambda r^2\), this upper bound gives
\[
 t\left(2+\frac{t}{t+d}-\frac{4t^2}{t^2+2dt+1}\right)
 +(\ell-2)t\left(1-\frac{2t^2}{t^2+2dt+1}\right).              \tag{19}
\]
In the second term the factor after \(\ell-2\) is at most \(1/2\).
It increases in \(d\), and at \(d=1\) we have
\[
 \frac12-t\left(1-\frac{2t^2}{(t+1)^2}\right)
 =\frac{(t-1)^2(2t+1)}{2(t+1)^2}\ge0.
\]

Denote the first term in (19) by \(F(t,d)\). Here is a polynomial
verification of \(32F(t,d)\le33+25d\). Write \(u=t-1\ge0\),
\(z=d/(1-d)\ge0\), using continuity at \(d=1\). Clearing the
positive denominators gives
\[
 (1+z)^3(t+d)(t^2+2dt+1)(33+25d-32F)
       =P_0+zP_1+z^2P_2+z^3P_3,
\]
where substitution of \(d=z/(1+z)\) gives
\[
 \begin{array}{rl}
 P_0=&32u^4+161u^3+195u^2+68u+2,\\
 P_1=&96u^4+380u^3+375u^2+54u-4,\\
 P_2=&96u^4+277u^3+112u^2-136u+24,\\
 P_3=&32u^4+58u^3-68u^2-72u+80 .
 \end{array}
\]
We have \(P_0\ge2,\ P_1\ge-4\). Using
\(u^3\ge3v^2u-2v^3\) at \(v=3/10\), which follows from
\((u-v)^2(u+2v)\ge0\), gives
\(P_2\ge112u^2-62u+9>0\) by the discriminant. Finally
\[
 P_3=2(u+2)\left[(16u+71/3)(u-5/6)^2+u/3+385/108\right]\ge12.
\]
Thus the polynomial is at least \(2-4z+12z^3>0\), with its minimum
on the nonnegative axis at \(z=1/3\). This proves (18).

For the constant estimates we use \(25/8<\pi<22/7\). One hand check
is to write \(\pi/4=\arctan(1/2)+\arctan(1/3)\) by angle addition.
For both arguments \(x\), the sum
\(\sum_{j=0}^{k-1}(-1)^j x^{2j+1}/(2j+1)\) is a lower bound at
\(k=4\) and an upper bound at \(k=5\), by integrating the finite
geometric series for \(1/(1+x^2)\) with its remainder. Adding and
multiplying by four gives bounds strictly between \(25/8\) and \(22/7\).

For \(\ell=2\), \(\lambda=\sqrt{1-d^2}/\pi\). By
\(2\sqrt{1-d^2}+d\le\sqrt5\) and completing the square,
\[
 32\pi C\le\frac{(33+25d)(\sqrt5-d)}2
 \le\frac{(33+25\sqrt5)^2}{200}
 <\frac{89^2}{200}<40<32\pi\frac25.
\]
For the second bound in (17), \(q=\arccos(d)/\pi\), so
\(1-q=1/2+\arcsin(d)/\pi\ge1/2+d/\pi\).
Using \(\sqrt{1-d^2}\le1-d^2/2\) and dropping the negative cubic,
\[
 \pi C-\frac{2d}{3}
 \le \frac{33}{32}+\frac{11d}{96}-\frac{33d^2}{64}
 \le \frac{33}{32}+\frac{11}{1728}<\frac{25}{24}<\frac{\pi}{3}.
\]
For \(\ell=9/4\), \(c\le1/3\), so \(q=2\arcsin(c)/\pi\le1/3\).
Here the first bound in (17) implies the second. In fact
\[
 C=\frac{2cs}{32\pi}(62-50c^2)
 \le\frac{2(62-50/9)}{3\cdot32\pi}<\frac25 ,
\]
since \(c(62-50c^2)\) is increasing up to \(c=1/3\).
This finishes both constant checks.

## 7. [proved] Summing at a cut

Take \(z=Y_j\) with \(j\) the first index of that location in
descending order, so all roots there are included in \(k\ge j\).
Put \(r_k=e^{2(Y_k-z)}\) for \(k\ge j\).
Extending \(B_T(x)=\int_x^\infty T\) to all real \(x\), we have
\(0\le B_T(x)\le q\). With \(A_a(z)=\int_z^\infty a\), the definition
of the counting density gives
\[
 \rho_j=N A_a(z)+\sum_{k\ge j} B_T(z-Y_k)+\sum_{k<j} B_T(z-Y_k).
\]
All sums over indices here stop at \(m-1\). Use (18), then (14),
then (17). This is the point at which the root locations matter,
\[
 \begin{split}
 \ell\lambda\sum_{k\ge j}r_k H(r_k)
      +\sum_{k\ge j} B_T(z-Y_k)
 &\le C\sum_{k\ge j} r_k^2\\
 &\le C\sum_{k\ge j}(\rho_j/\rho_k)^2\\
 &\le \rho_j-qj\\
 &\le N A_a(z)+\sum_{k\ge j} B_T(z-Y_k).
 \end{split}
\]
The last line uses the bound \(q\) on each of the \(j\) omitted
scattering tails. The displayed sums of \(B_T\) cancel. Multiplying
what remains by \(2c e^{2z}/(N\ell\lambda)\) yields
\[
 R(z)\le \frac{\pi e^{2z}}{\ell s} A_a(z),\qquad
 A_a(z)=\frac{s}{\pi}\int_0^{e^{-2z}}\frac{dv}{1+2cv+v^2}
       \le\frac{s}{\pi}\frac{e^{-2z}}{1+c e^{-2z}} .
\]
This proves (13) at the roots. Between roots \(R(z)\) is nonincreasing
because \(H\) is increasing and \(e^{2(y_j-z)}\) decreases. The
right side of (13) is nondecreasing. Before the leftmost root the
sum is zero. Thus (13) holds on the whole line, proving (11) and (2).

For comparison, an inequality with zero excess for a single kernel on \([y,\infty)\)
would imply \(k(+\infty,y)\le2k(y,y)\). For \(0<c<1/\sqrt2\)
the ratio \(k(+\infty,y)/(2k(y,y))\) tends to \(1+d>1\) as
\(y\to\infty\), by (12). Allowing either sign in \(H\) and retaining
the scattering tails in (18) avoids that obstruction.

## 8. [proved] Field, phase, and bond scale

For the physical bond the forward down-spin hop is
\((J_\perp+iD)/2=-J e^{i\alpha_0}/2\), and the reverse hop is its
conjugate. Let \(\Phi_N\in[-\pi,\pi]\) satisfy
\(e^{i\Phi_N}=e^{iN\alpha_0}\). In the basis of down-spin positions,
multiplication by \(\exp(i\sum_{\text{occupied }x}\chi_x)\) adds
\(\chi_{x+1}-\chi_x\) to a forward phase under conjugation. Set
these differences to \(\Phi_N/N-\alpha_0\) modulo \(2\pi\). Their
sum vanishes modulo \(2\pi\), so this puts the same phase
\(\phi=\Phi_N/N\) on every forward hop. The construction works on
both even and odd rings and on the two bonds at length two.

Write \(F_N^\Phi(m)\) for the sector minimum with this hopping phase
and zero field. For any test vector, replacing its components by their
absolute values and all hops by negative real hops cannot increase the
energy. This holds bond by bond by
\(\operatorname{Re}(e^{i\phi}\bar u v)\le |u||v|\).
For the reverse estimate use the real ground vector of \(H_N^0\) in
the sector as a trial vector. The imaginary antisymmetric part of
the hopping has zero expectation there. If \(K_N\) is just the
negative real hopping operator, the expectation changes by
\((\cos\phi-1)\langle K_N\rangle\).

We can bound \(-\langle K_N\rangle\) by the negative of its sector
minimum. At \(c=0\), (6) gives that minimum by a geometric sum,
\[
 -J\sum_{i=1}^m\cos\left(\frac{2\pi}{N}\left(i-\frac{m+1}2\right)\right)
 =-J\,\frac{\sin(\pi m/N)}{\sin(\pi/N)} .
\]
The formula holds by spin reversal also above half filling, and
vanishes at both polarized sectors. Consequently
\[
 0\le F_N^\Phi(m)-F_N(m)
 \le J(1-\cos(\pi/N))\frac{\sin(\pi m/N)}{\sin(\pi/N)}
 \le J\tan\frac{\pi}{2N}.                                      \tag{20}
\]

The field energy in sector \(m\) is \(B(m-N/2)\). Let \(n\) minimize
the actual energy at \(L\) and use \(2n\) as a trial sector at \(2L\).
The two field contributions cancel. Apply the lower bound in (20) at
\(L\) and the upper bound at \(2L\), and use (2). This gives
\[
 L(E_{2L}-2E_L)\le J\left(\pi s\,b(c)+L\tan\frac{\pi}{4L}\right).
\]

The scale in the question is in fact half the range of the four
numbers
\[
 J_z/4+B/2,\quad J_z/4-B/2,\quad -J_z/4+J/2,\quad -J_z/4-J/2.   \tag{21}
\]
These are the original eigenvalues. Discarding a common scalar, a
gauge \(o\otimes1-1\otimes o\) leaves the parallel-spin diagonal
expectations fixed. On compression to the opposite-spin pair it leaves
the off-diagonal hopping unchanged and adds opposite diagonal entries
\(\pm(o_{\uparrow\uparrow}-o_{\downarrow\downarrow})\). Thus the
compressed eigenvalues can only move apart about \(-J_z/4\).
The extremal Rayleigh quotients on these subspaces bound the full
extrema from within. No gauge can reduce the original range, and
zero gauge attains it. In particular \(M\ge J/2\).

Dividing gives the first bound in (1). For \(0<x\le\pi/8\),
\(\tan x/x\) increases since \(x-\sin x\cos x\ge0\), by differentiating
the latter from zero. Thus \(2L\tan(\pi/(4L))\) is largest at \(L=2\),
where it equals \(4(\sqrt2-1)\). Use \(s\, b(c)\le\sqrt2\) and
\(\sqrt2<10/7,\ \pi<22/7\) to obtain (1).

## 9. [proved] Checks and the lower bound used for diagonalization

At \(c=0\), (9) has \(v=w\), and the centered roots give the free
sum in §8. For \(L=2,n=1\) at zero field and negative real hopping,
\(F_2(1)=-J\) and \(F_4(2)=-\sqrt2 J\). They are the respective
ground energies by the same free sum, and \(M=J/2\). Hence
\(Q_2=8-4\sqrt2\). This checks the doubled bond at \(L=2\).
The estimate also covers \(d=0\) at \(\eta=\pi/4\), with no division
by \(d\). The hopping scale multiplies both sides of (2), and
\(Q_L\) is dimensionless. For all fields either polarized sector
doubles with zero sector defect.

Here is the reason some large spin sectors can be omitted in the
numerical check. At zero field the spectra in sectors \(m\) and
\(N-m\) agree even with hopping phase, since spin reversal and complex
conjugation each reverse the phase. For \(0\le m\le N/2\) the lower
of the two field shifts is \(|B|(m-N/2)\). Remove the phase for a
lower bound as in (20). Relative to the polarized energy, the
untwisted zero-field operator is
\[
 H_N^0+NJc/4=(1-c)K_N+
 c\left(-J\sum_x {\bf S}_x\cdot{\bf S}_{x+1}+NJ/4\right).
\]
The parenthesis is positive semidefinite because each bond is \(J\)
times the singlet projection. This follows by diagonalizing the
opposite-spin block with diagonal \(J/2\) and off-diagonal \(-J/2\),
the parallel entries being zero. The free minimum from §8 now gives
the lower bound
\[
 N(J_z/4-|B|/2)+m|B|
       -(J+J_z)\frac{\sin(\pi m/N)}{\sin(\pi/N)}.                \tag{22}
\]
The spin script for \(N>18\) skips a sector only if this lower bound
exceeds an energy already attained, with a numerical buffer. The
reported eigenvalues are floating point checks. The analytic proof of
(1) is independent of the diagonalizations.

## Appendix. [proved] An independent energy estimate by counting

This gives the earlier, weaker bound \(K<36\) recorded in PROGRESS.md.
It uses §§2 and 8 and replaces §§3 to 7. The argument is a version of
the [C200 counting method](_C200_PROOF.md), §4.6. The new points here
are the cancellation in A.2 and the sign of the bulk term in A.3.
Throughout, \(N\) is a single ring length, \(1\le m\le N/2\),
\(\nu=m/N\), and \(y_i\) solve the centered equations in §2.

The additional complex analysis input in A.3 is the residue theorem
on a rectangle. If a function is meromorphic on a neighborhood of a
closed rectangle with finitely many poles inside and none on the
boundary, its integral counterclockwise along the boundary is \(2\pi i\)
times the sum of its interior residues. See Ahlfors, Complex Analysis,
3rd ed., Ch. 4, §5. For changes of integration order one may use the
Fubini–Tonelli theorem for Lebesgue measure on intervals. A nonnegative
measurable function on their product has the same integral in either
order, possibly infinite. For an absolutely integrable measurable
function the two iterated integrals exist with finite inner integrals
almost everywhere and equal the product integral. See Folland, Real
Analysis, 2nd ed., Theorem 2.37. All such intervals are sigma finite.
The functions here are piecewise continuous or limits thereof.

### A.1. The occupied interval

Let \(g(x)=N^{-1}\#\{i:y_i\le x\}\), and let
\(P(t)=\max(0,\min(t,\nu))\). Shift the scalar counting function by
\(\nu/2\), writing convolution on the line as \(*\). The two functions
to compare are
\[
 z=\frac{p}{2\pi}+\frac{1-q}{2}\nu+T*g,\qquad
 Z=\frac{p}{2\pi}+\frac{1-q}{2}\nu+T*P(Z).
\]
Indeed \(\int_{y_i}^\infty T(x-u)\,du=q/2+\theta(x-y_i)/(2\pi)\),
so \(z(y_i)=(i-1/2)/N\). For the second equation iterate the right
side starting at the zero function. Successive uniform differences
decrease by a factor at most \(q\le1/2\), since \(P\) is 1-Lipschitz.
Summing the geometric majorant gives uniform convergence to a unique
bounded fixed point. The iterates are increasing in \(x\) after the
first step, and the fixed point is strictly increasing by the \(p\)
term. Reflection \(Z(x)\mapsto\nu-Z(-x)\) preserves the equation.
Its limits at minus and plus infinity are
\[
 -(1-q)(1-2\nu)/4,\qquad \nu+(1-q)(1-2\nu)/4 .
\]
Indeed the limiting equations replace the convolution by \(q\) times
the clamped limiting value, by first restricting its integration
variable in \(T\) to a large bounded interval and then bounding the
remainder by the integrable tail. The displayed limits solve those
scalar contractions.

Let \(I=[-Q,Q]\) be the closure in \(\mathbb R\) of \(0<Z<\nu\),
with \(I=\mathbb R\) if \(\nu=1/2\). Write
\[
 T_I f(x)=\int_I T(x-y) f(y)\,dy,\quad
 \mathcal R=(1-T_I)^{-1}=\sum_{j=0}^\infty T_I^j,\quad
 r=Z'|_I=\mathcal R a.
\]
For the last identity, differentiate the fixed point equation and
integrate by parts in the convolution. The derivative of \(P(Z)\)
is \(1_I Z'\) away from the endpoints, with no jumps of \(P(Z)\).
Differentiation is justified since all derivatives of \(T\) used
here decay exponentially and \(P(Z)\) is bounded. The series for
\(\mathcal R\) converges on bounded functions, preserves positivity
and has norm at most \(1/(1-q)\), since \(T_I\) has norm at most
\(q\). We have \(\int_I r=\nu\).

Put \(\delta=g-P(Z)\) and \(u=z-Z=T*\delta\). The centered levels
give \(\|g-P(z)\|_\infty\le1/(2N)\) by rounding to the closest
multiple of \(1/N\). Therefore
\[
 \|\delta\|_\infty\le\frac{1}{2N(1-q)}\le\frac1N,\qquad
 \|u\|_\infty\le\frac{q}{2N(1-q)}\le\frac1{2N}.                 \tag{A1}
\]
Every \(Z(y_i)\) belongs to \([0,\nu]\), so \(\delta\) vanishes
outside \(I\). In the full-line case it decays exponentially at
both ends by the density formula proved in A.3.

### A.2. Energy error and the odd kernel

Define a comparison energy per site and a continuum velocity by
\[
 e(\nu)=-Jc/4+\int_I \epsilon r,\qquad v=\frac{\mathcal R\epsilon'}{r}.
\]
These definitions require no thermodynamic identification. In
particular \(e(\nu)\) is the same for any two rings at the same filling.
By positivity and \(|\epsilon'|\le2\pi Js\,a\), \(|v|\le2\pi Js\).
Integrating the difference of the two counts against the energy
gives, by (6),
\[
 F_N(m)/N-e(\nu)
   =-\int_I \epsilon'(x)\delta(x)\,dx
   =-\int_I v r\,(\delta-u)\,dx .
\]
The first identity follows by summing integration by parts between
the jumps, using the zero limits of \(\delta\) outside the root
range at infinity. The second uses
\(\epsilon'=v r-T_I(v r)\) and the evenness of \(T\). The double
integral is absolutely convergent since \(r\) is integrable and
\(v,\delta\) are bounded.

On \(I\) let \(H=\delta u-\delta^2/2=(u^2-(g-z)^2)/2\).
This is continuous through each root. There \(g-z\) jumps from
\(-1/(2N)\) to \(1/(2N)\). Also \(|g-z|\le1/(2N)\) on \(I\),
by rounding when \(z\in[0,\nu]\) and by (A1) when \(z\) is outside
that interval. Hence \(|H|\le1/(8N^2)\). At the endpoints \(H\)
has zero limit, by continuity from outside \(I\), including the
case of an endpoint root. For \(I=\mathbb R\), use \(\delta\to0\).
Between roots, \(\delta'=-r\), so
\[
 H'=r(\delta-u)+\delta u',\qquad
 F_N(m)/N-e(\nu)=\int_I v'H+\int_I v\delta u'.                 \tag{A2}
\]

The second integral has the symmetrization
\[
 \frac12\int_{I^2}(v(x)-v(y))T'(x-y)\delta(x)\delta(y)\,dx\,dy .
\]
Here \(T'\) is odd, bounded and integrable, and \(\delta\) is
integrable by A.1 and A.3. For \(x>y\), bound the velocity difference
by \(\int_y^x |v'(t)|\,dt\). The two orderings cancel the factor
\(1/2\). At fixed \(t\) we may enlarge the ranges to the two whole
half-lines, since \(-T'(x-y)\ge0\) there. Their integral is
\[
 \int_{-\infty}^t dy\int_t^\infty dx\,[-T'(x-y)]
       =\int_{-\infty}^t T(t-y)\,dy=q/2.
\]
Thus with \(\operatorname{Var}_I(v)=\int_I|v'|\),
\[
 |F_N(m)/N-e(\nu)|
 \le \left(\frac{1}{8N^2}+\frac q2\|\delta\|_\infty^2\right)
          \operatorname{Var}_I(v)
 \le \frac{3}{8N^2}\operatorname{Var}_I(v).                    \tag{A3}
\]
This step avoids estimating \(1/r\) on cells near \(Q\).

### A.3. The sign in the continuum velocity derivative

Write \(\gamma=\pi-\eta,\ b_0=\pi/\gamma,\ A_0=\pi Js\), and
\[
 w(x)=\frac{b_0}{2\pi\cosh(b_0 x)}.
\]
We first verify \(w=a+T*w\). For real \(x\) integrate
\(w(z)\coth(z-x)\) on the rectangle with real parts \(\pm R_0\)
and imaginary parts \(\pm\gamma\), \(R_0>|x|+1\). Since
\(\gamma<\pi\), the only poles inside are \(x,\ \pm i\gamma/2\).
The vertical integrals tend to zero as \(R_0\to\infty\) by exponential
decay of \(w\) there. On the horizontal sides \(w(y\pm i\gamma)=-w(y)\).
Using the period \(i\pi\) of \(\coth\), the bottom minus top integrals
in the increasing real direction sum to
\[
 \int_{\mathbb R}w(y)
  [\coth(y-x-i\eta)-\coth(y-x+i\eta)]\,dy=2\pi i(T*w)(x).
\]
Indeed the difference with shift \(\pm i\eta\) is
\(2i\sin(2\eta)/(\cosh(2(y-x))-\cos(2\eta))\).
The residue at \(x\) is \(w(x)\). Those of \(w\) at \(\pm i\gamma/2\)
are \(\pm1/(2\pi i)\), so the other two residues of the integrand
sum to
\[
 \frac{\coth(-x+i\gamma/2)-\coth(-x-i\gamma/2)}{2\pi i}
 =-\frac{\sin\gamma}{\pi(\cosh 2x-\cos\gamma)}=-a(x).
\]
This proves the identity. On the full line, uniqueness gives \(r=w\).
Differentiating with the derivative on \(w\) gives
\(v=-A_0 w'/w=A_0 b_0\tanh(b_0 x)\), with variation
\(2A_0 b_0\le4A_0\). This also supplies the decay used above.

For \(Q<\infty\), put \(U=\mathcal R\epsilon'=-A_0\mathcal R a'\),
\(G_\pm=\mathcal R[T(\cdot\mp Q)]\). The kernel is even and
nonincreasing in absolute distance. On odd functions its restriction
to \(0\le x,y\le Q\) uses the nonnegative kernel
\(T(x-y)-T(x+y)\). Iterating this observation shows that \(U\)
and \(G_+-G_-\) are nonnegative on \([0,Q]\), since the same is
true for their odd inputs. The function \(r\) is even.
For \(f=g+T_I f\), differentiating and integrating by parts give
\(f'=\mathcal R g'-f(Q)G_++f(-Q)G_-\). In particular
\[
 r'=\mathcal R a'-r(Q)(G_+-G_-),\qquad
 U'=-A_0\mathcal R a''-U(Q)(G_++G_-).
\]
This proves \(r'\le0\) on the positive half. Dividing \(U\) by \(r\)
and differentiating,
\[
 v'= A_0\frac{(\mathcal R a')^2-r\mathcal R a''}{r^2}
  -\frac{r(Q)}{r}\,[v(Q)(G_++G_-)-v(G_+-G_-)].                \tag{A4}
\]

The first term in (A4) is nonnegative. To prove it write
\(T_{\rm out} f(x)=\int_{\mathbb R\setminus I}T(x-y)f(y)\,dy\).
Restrict the full-line identity and its first two derivatives to
\(I\) and apply \(\mathcal R\). For \(k=0,1,2\) this gives
\[
 \mathcal R a^{(k)}
       =w^{(k)}-\mathcal R T_{\rm out} w^{(k)} .
\]
All derivatives of \(w\) here decay exponentially. At fixed \(x\in I\)
let \(p_0=\tanh(b_0 x)\), \(p_y=\tanh(b_0 y)\), and introduce the
positive linear functional on bounded exterior functions
\[
 D_x(f)=\frac{[\mathcal R T_{\rm out}(w f)](x)}{r(x)}.
\]
Since \(w/r=1+D_x(1)\), \(w'=-b_0 p_y w\) at \(y\), and
\(w''=b_0^2(2p_y^2-1)w\) there, we obtain
\[
 \begin{split}
 -\frac{\mathcal R a'}{b_0 r}&=p_0+D_x(p_0-p_y),\\
 \frac{\mathcal R a''}{b_0^2r}&=2p_0^2-1+2D_x(p_0^2-p_y^2).
 \end{split}
\]
Squaring the first line and subtracting the second gives
\[
 1-p_0^2+2D_x(p_y(p_y-p_0))+[D_x(p_0-p_y)]^2\ge0
\]
because \(|y|\ge Q\ge|x|\) on the exterior. This proves the sign.

On \([0,Q]\), (A4) now gives
\(\max(-v',0)\le v(Q)(G_++G_-)\), using \(r(Q)\le r(x)\).
Reflection and the integral norm of \(T_I\) give
\[
 \int_0^Q (G_++G_-)=\int_I G_+
 \le\frac1{1-q}\int_I T(x-Q)\,dx\le\frac{q}{2(1-q)} .
\]
Indeed, \(\int_I T_I f\le q\int_I f\) for any nonnegative integrable
\(f\) by integrating in \(x\) first. Sum the geometric series.
Since \(v\) is odd, we conclude
\[
 \operatorname{Var}_I(v)=2v(Q)+4\int_0^Q\max(-v',0)
 \le \frac{2v(Q)}{1-q}\le \frac{4A_0}{1-q}.
\]
The full-line case satisfies the same final bound. In (A3) this yields
\[
 |F_N(m)-N e(\nu)|\le \frac{3\pi J}{2N}\frac{\sin\eta}{1-q}
                  \le \frac{3\sqrt2\,\pi J}{2N}.              \tag{A5}
\]
The last inequality uses \(1-q=2\eta/\pi\) and the decrease of
\(\sin\eta/\eta\) from \(\pi/4\) to \(\pi/2\), since
\((\sin\eta-\eta\cos\eta)'=\eta\sin\eta\ge0\) starting at zero.
Doubling cancels the comparison energy and multiplies the coefficient
in (A5) by \(2+1/2\). With (20) and \(M\ge J/2\) the resulting bound is
\((15/2)\sqrt2\,\pi+4(\sqrt2-1)<36\), using the rational bounds
in §8. This completes the second route.

### A.4. A consequence of the two estimates

Equation (A5) identifies \(e(\nu)\) as the limiting energy per site
along all lengths at this fixed rational filling. Combining this
identification with (2) sharpens the error. Put
\(e_k=F_{2^kN}(2^km)/(2^kN)\). Then
\[
 |e_{k+1}-e_k|\le\frac{\pi Js\,b(c)}{2\cdot4^k N^2}.
\]
Sum from \(k=0\) to infinity using the limit \(e(\nu)\) and multiply
by \(N\). The resulting single-ring bound is
\[
 |F_N(m)-N e(m/N)|\le\frac{2\pi J s\,b(c)}{3N}.                \tag{A6}
\]
The empty sector has \(e(0)=-Jc/4\) and zero error. Extend to
\(\nu>1/2\) by spin reversal.
