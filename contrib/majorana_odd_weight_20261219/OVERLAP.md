# A finite-dimensional bound for a change of seam

## Two copies

Work in the irreducible representation of $2D$ Hermitian
Majoranas with $\{\gamma_i,\gamma_j\}=2\delta_{ij}$.
For a complex orthonormal column frame $A$ with $A^TA=0$
let $\mathcal K_A$ be the common kernel of
$a(u)=u^\dagger\gamma/\sqrt2$ for its columns. We impose
no condition on the other modes. Take a second such frame
$B$, possibly of different size. Let $O$ be any contraction
in the Majorana algebra on a set of coordinates $S$, also
denoting the coordinate projection by $S$. Take unit vectors
$\phi\in\mathcal K_A$, $\psi\in\mathcal K_B$ with definite
fermion parity. Put $R=\bar A$ and assume
$$
    \ell=\operatorname{Tr}(R^\dagger S R)<1,\qquad
    W=(1-S)R (I-R^\dagger S R)^{-1/2}.
$$
Thus $W$ is an orthonormal frame outside the support
and $\|W-R\|_{\rm HS}^2\le 2\ell$, as follows by tracing
$W^\dagger R=(I-R^\dagger S R)^{1/2}$.

For each $0<q<1$ we have
$$
 |\langle\phi,O\psi\rangle|^4
 \ \le\ \exp\!\left(\frac{q\ell}{1-q}\right)
           \det(I-q W^\dagger B B^\dagger W).                 \tag{1}
$$
The estimate uses no Gaussian assumption on the vectors
and no expansion of $O$ into a sum with support-dependent
coefficients.

To prove it, take two copies, with Majoranas
$\gamma^{(1)}_i=\gamma_i\otimes I$,
$\gamma^{(2)}_i=P\otimes\gamma_i$, where $P$ is parity.
The annihilators
$$
             d_i=(\gamma^{(1)}_i+i\gamma^{(2)}_i)/2
$$
give the ordinary exterior algebra on $\mathbb C^{2D}$.
Both copied $a(u)$ kill $\phi\otimes\phi$ for each column
$u$ of $A$. By addition and subtraction, $d(u)=u^\dagger d$
and $d^\dagger(\bar u)$ kill it. In particular the modes
of $R$ are **filled**. Likewise the modes of $B$ are
**empty** in $\psi\otimes\psi$.

Let $N$ count holes on $W$, so
$N=\sum_{w\in W}d(w)d^\dagger(w)$, summing over columns.
It commutes with each of the two local algebras generated
by the copied Majoranas on $S$, since it is even and
supported outside $S$ in the doubled algebra.
For parity-homogeneous $O$ the product of its two local
copies differs from $O\otimes O$ by at most a right factor
$P\otimes I$.
This factor can be replaced by a sign **on the initial
vector**. Use that local product $F$ in the amplitude.
For general $O$ retain only the parity component connecting
the two vectors, still a contraction. Thus, taking
$e^{-2v}=1-q$ and using $[F,N]=0$,
$$
 |\langle\phi,O\psi\rangle|^2
   =|\langle\phi^{\otimes 2},F\psi^{\otimes 2}\rangle|
   \le \|e^{vN}\phi^{\otimes 2}\|\,
       \|e^{-vN}\psi^{\otimes 2}\|.                            \tag{2}
$$

## Two exterior powers

Regard a filled mode as empty for holes. The first
squared norm is bounded by the largest eigenvalue of
the exterior lift of $I+(e^{2v}-1)WW^\dagger$ compressed
to holes in $R^\perp$. Indeed the lift acts on each
exterior power by applying the one-particle map to every
factor, giving $e^{2vN}$ on the full Fock space.
Compression to an exterior algebra of a subspace is the
lift of the compression, by the determinant formula for
inner products of wedges. The compressed one-particle
matrix is at least the identity. Hence the largest lifted
eigenvalue is the product of all its eigenvalues, namely
$$
  \det(I+(e^{2v}-1)W^\dagger(I-RR^\dagger)W)
              \le e^{(e^{2v}-1)\ell}.
$$
Here $W^\dagger(I-RR^\dagger)W=R^\dagger S R$.

Use particles in $B^\perp$ for the other vector. If $r$
is the number of columns of $W$, the squared norm is bounded
by $e^{-2vr}$ times the largest lifted eigenvalue of the
same one-particle matrix now compressed to $B^\perp$,
since $N=r-\sum_{w\in W}d^\dagger(w)d(w)$. The bound becomes
$$
 e^{-2vr}\det(I+(e^{2v}-1) W^\dagger(I-BB^\dagger)W)
      =\det(I-qW^\dagger BB^\dagger W).
$$
Combining the bounds proves (1). For $S=0$ one can take
$q\uparrow1$ directly. Positive leakage makes it useful
to keep $q$ fixed.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
