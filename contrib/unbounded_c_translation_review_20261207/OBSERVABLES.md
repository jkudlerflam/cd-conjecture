# Measuring the physical period and the payload separately

## A Bragg peak and an interval entropy

For a bounded physical site or bond observable $O_j=T^jO_0T^{-j}$, set

$$
B_L(q)=L^{-1}\sum_{j=0}^{L-1}e^{iqj}O_j .
$$

A period-$b$ marker at one site or bond per cell has $|B_L(2\pi/b)|=1/b$ in each exact origin sector. In a translation eigenstate its mean vanishes, while $\langle B_L^\dagger B_L\rangle=1/b^2$. For the seven-state trimer use the **material** projector onto $W,A,B,X_A,X_B$. The limiting pattern is $1110^n$, so the amplitude at $q=2\pi/(n+3)$ is $\sin(3\pi/(n+3))/[(n+3)\sin(\pi/(n+3))]$. At fixed couplings a positive limiting Bragg weight tests long-range order in this harmonic. A pinning field of phase $\varphi$ selects an origin by taking $L\to\infty$ before the field tends to zero. If a selected pure state has primitive period $b$, its translation orbit has exactly $b$ members. [Trimer observable, limits and filling twist](../d7_trimer_translation_20261207/README.md)

Inside one origin, a compact critical theory gives $S_r(\ell)=(c/3)\log\ell+O(1)$ on the infinite line. Combining whole cells replaces $\log\ell$ by $\log(\ell/b)$, and moving the interval ends by at most $b$ sites changes its entropy by at most $2b\log d$. When the interval and its complement resolve the frozen origins, a cat with probabilities $p_r$ gives exactly $S(\ell)=\sum_r p_r S_r(\ell)-\sum_r p_r\log p_r$. At fixed $b$ only the propagating modes within a vacuum change the slope. Independent tensor factors add their slopes. A degeneracy exponential in $L$ gives a different thermodynamic problem and counting its entropy does not assign it a Virasoro $c$. [Frozen-sector entropy](../translation_breaking_and_c_20261207/README.md) · [Calabrese and Cardy](https://arxiv.org/abs/hep-th/0405152)

## A perfectly periodic material word in a free vacancy sea

**[Proved for the separated reference.]** Let $0<\rho<1$ be the density of *occupied* sites in the infinite zero-temperature spinless Fermi sea. Mark every $b$th occupied particle in its ordered sequence. Even perfect period $b$ in that sequence gives **zero physical Bragg weight at every nonzero wavevector** for this marker. All separations below are measured on the physical lattice. This statement tests the proposed liquid reference without assuming a microscopic interacting CFT.

Write $n_j\in\{0,1\}$, $N_I=\sum_{j\in I}n_j$, $z=e^{i\theta}$ and $\chi_s(z)=\langle z^{N_I}\rangle$ for an interval of $s$ sites. In a Slater sea $\chi_s=\det[1+(z-1)C_I]$, with $C_I$ the restricted one-body correlation matrix. For each eigenvalue $u\in[0,1]$, $|1+(z-1)u|^2=1-4u(1-u)\sin^2(\theta/2)$. Multiplication and $1-x\le e^{-x}$ give

$$
|\chi_s(z)|\le \exp[-2\sin^2(\theta/2)\,\mathrm{Var}(N_I)] .
$$

The sine kernel $C(r)=\sin(\pi\rho r)/(\pi r)$ gives $\mathrm{Var}(N_I)=\pi^{-2}\log s+O_\rho(1)$. Thus each $z=e^{2\pi i k/b}\ne1$ loses its phase coherence as $s\to\infty$. The determinant estimate is essential here because a count with diverging variance can still be fixed modulo $b$. [Abanov, Ivanov and Qian, Eqs. (7)–(9) and Appendix D](https://arxiv.org/pdf/1108.1355)

For the **local marker** $m_j$, average its material offset uniformly around the cycle. Fourier resolution of the condition that two occupied sites have the same index modulo $b$ gives

$$
\langle m_0m_s\rangle
= b^{-2}\sum_{z^b=1}\langle n_0n_s z^{N_{(0,s]}}\rangle .
$$

For $s\ge1$ and $z\ne1$, the summand is

$$
\frac{z}{(z-1)^2}\,[\chi_{s+1}(z)-2\chi_s(z)+\chi_{s-1}(z)] .
$$

Indeed, subtracting the two ways to remove one endpoint inserts $(z^{n_0}-1)(z^{n_s}-1)$ around the interior. Both end sites are occupied in the surviving term. Every nonconstant harmonic tends to zero. The $z=1$ summand tends to $\rho^2$ by the sine kernel, so $\langle m_0m_s\rangle\to(\rho/b)^2=\langle m_0\rangle^2$. For a contact probe that also fixes finitely many nearby occupations, conditioning on occupied sites changes the determinantal kernel by bounded rank. The count variance changes by $O(1)$, and inclusion-exclusion handles empty sites. The same dephasing estimate applies. The script below checks the local marker identity directly on a ring.

At $b>2$ the sharper free-sea result gives a leading oscillation at $q=2\pi\rho/b$ with envelope $s^{-2/b^2}$. For $b=24$ the exponent is only $1/288$. A nearly stationary profile on accessible sizes can therefore come from a floating pattern. On a compressible interacting branch the Gaussian theory predicts a positive dressed exponent. A commensurately pinned charge or a phase-separated ground state would require another analysis. At zero vacancy density the original physical marker is frozen. [Free counting asymptotics, Appendix B](https://arxiv.org/pdf/1108.1355#page=8) · [Physical translation, seam twists and marker harmonics](../../codex/work_C41/RESULT.md)

The two-length wrapper has a similar test on its *cell-index* chain. If the short length is $A$ and the long length is $A+1$, the physical marker positions obey $X_{j+s}-X_j=As+N_{\rm long}(j,j+s]$. In the free interior length sea, the pair phase $\langle e^{iq(X_{j+s}-X_j)}\rangle=e^{iqAs}\chi_s(e^{iq})$ vanishes for $q\notin2\pi\mathbb Z$. Averaging pairs over the markers therefore gives zero normalized Bragg weight. The feature at $2\pi/(A+\nu)$ measures the mean spacing at long-cell fraction $\nu$. The reference proof and the interacting prediction have different hypotheses. [Wrapper translation and gluing](../../codex/work_C13/RESULT.md)

## Two homogeneous XX controls

Write $X_{ij}^{\rm hop}=S_i^+S_j^-+S_i^-S_j^+$. On physical qubits take $H=-t\sum_j X_{j,j+p}^{\rm hop}$, $t>0$. This is the ordinary two-spin exchange with endpoint separation $p$. On $\mathbb Z$, or on rings $L=pM$ before taking even $M\to\infty$, the residue classes modulo $p$ are independent XX chains. On other rings the bond graph has $\gcd(L,p)$ cycles. Physical $T$ permutes the factors and shifts the wrapped factor by one subchain site. The product of the identical pure half-filled vacua is invariant. An interval contains $\ell_a=\lfloor\ell/p\rfloor$ or $\lceil\ell/p\rceil$ consecutive spins of each chain, hence

$$
S(\ell)=\sum_{a=1}^p S_{\rm XX}(\ell_a)=(p/3)\log\ell+O_p(1)\qquad(\ell\gg p).
$$

The same $p$ copies placed **on each site** have $H=-t\sum_{j,a}X_{(j,a),(j+1,a)}^{\rm hop}$, physical $d=2^p$ and nearest-neighbour range. Now $T$ translates every factor separately and $S(\ell)=pS_{\rm XX}(\ell)$. In each example the bulk vacuum has period one and $c=p$. The first uses increasing range and the second increasing microscopic dimension. Jordan–Wigner fermionization can be done independently on each leg of the first model. [Jin and Korepin, Hamiltonian (1), infinite-chain vacuum and entropy (62)](https://arxiv.org/pdf/quant-ph/0304108)

## A critical counterexample to sufficiency

For any $b\ge5$, the four-state selector has local marker $\#$, an interior head hop $LX\leftrightarrow XR$ of amplitude $-t$, a cost $K>4t$ per forbidden bond, and a chemical potential $\mu$ per marker. Its lowest energy per site at spacing $s$ is $[\mu-2t\cos(\pi/s)]/s$. At the prescribed interior $\mu$ precisely $b$ origins win on $b\mid L$, with a uniform-in-$L$ excitation gap at each fixed $b$. Each vacuum is a product of finite head ground states over its cells. This realizes arbitrarily long physical periods with zero gapless modes. [Four-state selector, Theorem 4](../../codex/work_C7/C7_result.md#L265)

Now tensor one critical XX spin onto **every physical site**, with the repeated bond $h_{\rm sel}\otimes I+I\otimes h_{\rm XX}$ on the corresponding pairs of factors. This gives fixed $d=8$, range one, and exactly the same $b$ translated periodic bulk vacua. Use even compatible rings and fix $b$ before taking the thermodynamic limit. In each vacuum only the two boundary cells can contribute selector entropy, bounded independently of $\ell$. The remaining interval entropy is exactly that of one XX chain. Thus $c=1$ for every $b$, within the compact critical class even as the spontaneous period diverges. [Selector proof](../../codex/work_C7/C7_result.md#L265) · [XX solution](https://arxiv.org/pdf/quant-ph/0304108)

## Reproduction

Run the following from the repository root. It uses the Python standard library and takes less than one second on the review machine. It sums the exact free-sea configuration probabilities and compares marked-site pairs with the counting identity at each finite separation. The infinite-distance conclusion follows from the analytic bound above.

~~~sh
python3 contrib/unbounded_c_translation_review_20261207/check_reference.py
~~~
