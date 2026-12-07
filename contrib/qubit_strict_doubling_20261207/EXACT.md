# An exact Ising–DM test of period doubling

**[Proved for this path]** A uniform, nearest-neighbor qubit chain can go from critical Ising to a gapless Dirac fermion and exhibit spontaneous translation symmetry breaking along the way. On the path below the two Néel vacua occur in a gapped interval. Their local order disappears when a Fermi pocket opens. This calculation tests the free-fermion mechanism and leaves the interacting qubit problem open.

## The path

With physical Pauli matrices, $J>0$, and $0\le s\le1$, take

$$
H(s)=\sum_j\left[JX_jX_{j+1}-hZ_j
-\frac{D}{2}(X_jY_{j+1}-Y_jX_{j+1})\right],
\qquad h=J(1-s),\quad D=2Js .
$$

The alphabet has two states and each bond is identical. On the infinite chain or an even ring set $\widetilde X_j=(-1)^j X_j$, $\widetilde Y_j=(-1)^j Y_j$, and $\widetilde Z_j=Z_j$. In this frame the Ising exchange is $-J$ and the DM coefficient is $+D/2$. The signed Bogoliubov dispersion, with a choice of momentum orientation, is

$$
\Lambda(k)=2\sqrt{J^2+h^2-2Jh\cos k}+2D\sin k .
$$

For $0\le h<J$, a negative-energy pocket first opens at $D>J$. Indeed, $J^2+h^2-2Jh\cos k-J^2\sin^2 k=(J\cos k-h)^2$. The DM term changes occupation energies while leaving the zero-DM Bogoliubov basis fixed. Antal, Rácz and Sasvári obtained this structure from the conserved Ising energy current. Their current contains a factor of $h$. Our microscopic DM coupling $D$ can be chosen independently, including at $h=0$. [Antal et al., Eqs. (1)–(5) and Fig. 2](https://arxiv.org/pdf/cond-mat/9612047#page=2)

| Parameter | Physical ground state in the thermodynamic limit |
| --- | --- |
| $s=0$ | One massless Majorana, Virasoro $c=1/2$, with unbroken one-site translation. |
| $0<s<1/2$ | The unfilled Bogoliubov band gives the ordinary ordered Ising wavefunctions. The two pure phases have $\langle X_j\rangle=\pm(-1)^j[1-(h/J)^2]^{1/8}$ and a bulk gap. Translation interchanges them. |
| $s=1/2$ | The band touches zero quadratically. This is the onset of finite pocket density. |
| $1/2<s\le1$ | The occupied pocket has two simple Fermi edges. There is one gapless fermion mode with $c=1$, and local period-two order is absent. |

On finite rings the ordered-phase doublet can be resolved in translation eigenstates. The staggered one-point function labels a selected thermodynamic pure phase. [Pfeuty, exact Ising magnetization](https://doi.org/10.1016/0003-4916(70)90270-8)

## The physical order correlations at $s=1$

Introduce Jordan–Wigner Majoranas in the rotated frame,

$$
a_j=\left(\prod_{l<j} Z_l\right)\widetilde X_j,\qquad
b_j=\left(\prod_{l<j} Z_l\right)\widetilde Y_j,\qquad
f_j=(b_j+i a_{j+1})/2 .
$$

Writing $n_j=f_j^\dagger f_j$, one has $\widetilde X_j\widetilde X_{j+1}=1-2n_j$ and $\widetilde X_j\widetilde Y_{j+1}-\widetilde Y_j\widetilde X_{j+1}=-i(b_jb_{j+1}+a_ja_{j+1})$. Reindexing the bulk sum gives

$$
H=-JL+\sum_k(2J+2D\sin k) f_k^\dagger f_k .
$$

At $D=2J$ the occupied interval is $[-5\pi/6,-\pi/6]$. Its density is $\rho=1/3$ and both Fermi velocities have magnitude $2\sqrt3 J$. Linearization gives a massless Dirac fermion. Equivalently, its single-interval entropy has coefficient $1/3$ multiplying $\ln\ell$. Regrouping the Majoranas into bond fermions changes only their assignment at the two interval ends and hence at most a bounded entropy term. On a periodic spin ring the identity $\prod_j X_jX_{j+1}=1$ fixes the domain-wall parity and Jordan–Wigner introduces a boundary twist. Neither changes these thermodynamic correlators. [Jin and Korepin, free-sea interval entropy](https://arxiv.org/abs/quant-ph/0304108)

The physical spin correlator is the parity of the number of domain walls between the two spins, times $(-1)^r$. For the $r$-site restriction $C_r$ of the filled-sea one-particle density matrix this gives

$$
\langle X_jX_{j+r}\rangle=(-1)^r\det(I-2C_r)
=(-1)^r\left[A\frac{\cos(\pi r/3)}{\sqrt r}+o(r^{-1/2})\right],\qquad A>0 .
$$

The momentum offset of the pocket is a diagonal unitary in $C_r$ and drops out of the determinant. The physical bond $B_j=X_jX_{j+1}=2n_j-1$ has uniform mean $-1/3$ and, for $r\ge1$, connected correlation $-4\sin^2(\pi r/3)/(\pi r)^2$. Thus neither the staggered spin nor dimerization survives at long distance. The mean physical chirality $\langle X_jY_{j+1}-Y_jX_{j+1}\rangle=2\sqrt3/\pi$ is uniform and conjugate to $D$. [Abanov, Ivanov and Qian, parity determinant and Eq. (B.21)](https://arxiv.org/pdf/1108.1355#page=11)

## Why other local order parameters also decay

Split any finite-support spin observable into Pauli words even or odd under $\prod_j Z_j$. Each even word is a finite Majorana polynomial. Wick's rule and the vanishing of each long-distance contraction imply clustering of two even words. For two separated odd words, their product contains a Jordan–Wigner string. Up to phase it is a product of Majoranas on an index set $S$ differing from a full interval by only finitely many indices at its ends.

Let $\Gamma$ be the pure real Majorana covariance, so $\Gamma\Gamma^T=I$. The magnitude of this string expectation is $|\operatorname{Pf}\Gamma_S|=\prod_a\nu_a$, with singular values $\nu_a$ occurring in pairs. Using $\ln\nu\le-(1-\nu^2)/2$ yields

$$
|\operatorname{Pf}\Gamma_S|\le
\exp\!\left[-\tfrac14\|\Gamma_{S,S^c}\|_{\rm HS}^2\right].
$$

At the endpoint the squared norm grows logarithmically, since it contains a positive multiple of $\sum_{d=1}^{r}d\,\sin^2(\pi d/3)/(\pi d)^2$. Changing finitely many indices changes the squared norm by $O(1)$ because each row and column has squared norm one. The same divergence holds throughout the open-pocket part of the path. Each nonzero jump of the piecewise smooth covariance symbol contributes a positive logarithm to $\sum_{d\le r}d\|\Gamma_d\|^2$. Cross terms between distinct jumps contain bounded sums $\sum_{d\le r}e^{id\theta}/d$. Consequently the two-odd-word expectation vanishes at large separation.

Two translation-related, locally distinct vacua would leave a nondecaying staggered correlation for some local observable in their symmetric mixture. Averaging this mixture over spin parity permits testing the two definite-parity components separately. Its even fermionic correlations are fixed by the filled sea because minimizing the free Hamiltonian fills every negative-energy mode and empties every positive-energy mode, up to a zero-measure set of momenta. The clustering test therefore excludes such a pair on this branch.

OpenAI Codex (GPT-6 family) derived the path and the all-local-observable bound. A direct four-site Pauli-matrix calculation checked the bond, DM and regrouped hopping identities. As a normalization check, forming $C_{ij}=\sin[\pi(i-j)/3]/[\pi(i-j)]$, with $C_{ii}=1/3$, gives $\sqrt r\det(I-2C_r)=0.632021,0.632175,0.632213$ for $r=24,48,96$. These spot checks were made by the same author.
