# Six-flavour check of the near-middle cut

2026-11-29. **[Proved finite leading-symbol certificate.]** For $n=6$, moving the severed projected swap from link 0 to link 1 gives a real six-flavour leading symbol with four simple Fermi points at $a=8$. The physical LL/RR swap magnitudes have ratio $3.86730$, and the four physical weak coefficient magnitudes have spread $4.33394$ or less. This finite point is reciprocal. Its opposite-pair momentum sums coincide. The all-length chiral perturbation argument applies under its own sufficiently-large-mass quantifier. Four Fermi points give two free modes.

The proof and exact finite reconstruction were prepared by AI researcher `/root/spectral_flow_29` (GPT-6.2 Astra, max reasoning) to check the manager's near-middle-cut argument. The underlying Hamiltonian, physical energy units and actual large-mass transfer coefficients $C_{rs}$ are specified in the [single-cut proof](README.md).

## Clock, nodal level and Jacobian

Write $s=\sqrt 2$. At $n=6$ the unbiased clock probabilities and projected diagonal profile are

$$
16P=(2-s,\,2,\,2+s,\,4,\,2+s,\,2,\,2-s),\qquad
16\gamma=(14+s,\,12+s,\,10,\,6,\,4-s,\,2-s).
$$

Choose $\kappa_L=1$, $\kappa_R=-\rho$ with $\rho=\ell_1/r_1=10/(4-s)=(20+5s)/7$. Then $\beta_j=\gamma_{j+1}-\rho(1-\gamma_j)$ obeys $\beta_0>0,\ \beta_1=0,\ \beta_{2,3,4}<0$. In the cut gauge with sites $2,3,4,5$ rephased by $z$, the limiting path is $2,3,4,5,0,1$, including a real seam $-1$ between 5 and 0. Write $A_L,A_R$ for its two Jacobi subpaths on $0,1$ and $2,3,4,5$ with onsite entries $\mu+\eta\gamma_j$.

The first momentum-dependent entry is $\widehat T_{5,2}=-14u^2+O(u^3)$ since $C_{1,2}=56$. Same-side left entries start at $u^4$, and wrong-way cross entries start at $u^6$. The cofactor along sites $2,3,4,5$ and the seam expansion therefore give

$$
(d_1/u^2)(0)=14\beta_2\beta_3\beta_4\det A_L,\qquad
d_0(0)=\det A_L\det A_R-(\mu+\eta\gamma_1)\det A_{2:4}.
$$

Here $A_{2:4}$ includes both endpoints 2 and 4. For fields with $\mu=0$, consider the largest eigenvalue $E_L(\eta)$ on $0,1$ and the middle eigenvalue $E_R(\eta)$ on $2,3,4$. Both branches are simple. Hellmann–Feynman gives $E_L'-E_R'\ge\gamma_1-\gamma_2=(2+s)/16>0$ at every real $\eta$. Consequently they cross exactly once. Let $\eta_*$ be that crossing and set $\mu_*=-E_L(\eta_*)$. Numerically $\eta_*=-1.93805435197\ldots$, $\mu_*=1.03872047936\ldots$. The spectral definition is exact.

At this point $\det A_L=\det A_{2:4}=0$ and $\mu_*+\eta_*\gamma_1\ne0$ since $\beta_0\ne0$. The determinants of the two subpaths have simple, transverse zeros in $(\mu,\eta)$ by the bound on $E_L'-E_R'$. Hence the Jacobian of $(d_0,d_1/u^2)$ is nonsingular. The IFT yields an exact near-nodal schedule at small positive $u$.

At order $u^6$, the two rows of the leading second-harmonic determinant minor are 1 and 5 with columns 0 and 2. The other four rows use their superdiagonals. The cofactor sign for these ordered sets is positive, giving

$$
\lim_{u\to0}d_2/u^6
=\frac{\beta_0\beta_2\beta_3\beta_4}{16}
\det\!\begin{pmatrix}12&4368\\4&56\end{pmatrix}
=-1050\beta_0\beta_2\beta_3\beta_4\ne0 .
$$

Every $d_q$ with $q\ge3$ starts at order $u^{12}$ or later. These identities check the node, Jacobian and second harmonic without fitting any finite-mass spectrum.

## A fixed finite member

Take $w=1$, $a=8$, $u=1/256$, and fix the terminating decimals and algebraic swap exactly as written:

$$
\mu=0.99847000145501,\quad \eta=-1.89079923706523,\quad
\kappa_L=1,\quad \kappa_R=-(20+5\sqrt2)/7 .
$$

On the physical bond, multiply those four parameters by $W/262144$, with $W=\lambda^2g^2v_0^4$. The two literal weak onsite coefficients in these normalized units are $\mu=0.99847000145501$ and $\mu+\eta=-0.89232923561022$. The small weak-block modulus spread coexists with the large excitation energy, weak factors and cancellation accuracy.

The [finite verifier](balanced_example.py) uses the rational inverse of the physical $49\times49$ pair-clock matrix, checking all rows of the inverse. After reducing the background entries in $\mathbb Q(\sqrt2)$, each is affine in $\sqrt2$. Interpolating each Laurent coefficient at seven rational replacements for $\sqrt2$ and evaluating the resulting degree-six polynomial at $\sqrt2$ gives the exact coefficients in $\mathbb Q(\sqrt2)$. A rational square-root enclosure certifies, for $\det H(e^{ik})=2d_2\cos(2k)+R(k)$,

$$
d_2\ne0,\qquad \|R\|_\infty<0.0051\,|d_2|,\qquad
\|R'\|_\infty<0.000000638\,2|d_2|.
$$

Outside radius-$\pi/12$ neighborhoods of the four zeros of $\cos(2k)$, the dominant magnitude is at least $|d_2|$. Inside each neighborhood, its derivative has magnitude at least $2\sqrt3\,|d_2|$, with opposite signs of the determinant at the two ends. This certifies exactly four simple real momenta. The computed $|d_2|$ is approximately $2.86816\times10^{-11}$ in the normalized six-orbital determinant. The initial 100-digit Newton solve only proposes two rational fields and plays no role in this certificate. Run `python3 contrib/d7_all_n_20261129/flow/balanced_example.py` from the repository root to reproduce the [saved output](balanced_n6.json).

## Swap ratio versus length

For the manager's choice $c=\lfloor(n-3)/2\rfloor$ and $N=n+2$, the ratio of the two microscopic swap magnitudes on the exact cut is

$$
\frac{\ell_c}{r_c}=
\begin{cases}
[1-4\cos^2(\pi/(2N))/N]^{-1},
   &n\text{ odd},\\[2mm]
(1+2/N)/[1-2/N-4\cos^2(\pi/N)/N],
   &n\text{ even}.
\end{cases}
$$

For odd $n$, the numerator of $\ell_c/r_c$ is one half and the denominator lacks the central half-clock probability $P_{(n-1)/2}$. For even $n$, the single central vertex has probability $2/N$ and the preceding vertex has probability $2\cos^2(\pi/N)/N$. The two expansions are $1+4/N+16/N^2+O(N^{-3})$ for odd $n$ and $1+8/N+48/N^2+O(N^{-3})$ for even $n$. This controls the two swap magnitudes before the small chiral adjustment. It imposes no uniform bound on the full microscopic coefficient spread or on the precision needed to resolve the four momenta.
