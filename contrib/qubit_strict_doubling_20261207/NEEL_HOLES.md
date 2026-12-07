# Two holes in the staggered crystal of the blockaded qubit chain

**[proved for the specified effective Hamiltonian]** An ordinary nearest-neighbour hopping \(w\) induces an attractive two-hole interaction at second order about the unperturbed checkerboard. The thermodynamic limit of the finite-ring coefficient is

\[
\lim_{M\to\infty}(M-1)(\delta E_2-2\delta E_1)
    =-\frac{6\sqrt {10}}5\,\frac{(\operatorname{Re}w)^2}{a}.
\tag{1}
\]

Here \(2M\) is the physical circumference, \(a=|\Delta|^2/U\), and \(\delta E_h\) is the coefficient of \(s^2\) when the hopping is \(s w\). The order of limits is expansion at fixed \(M\), then \(M\to\infty\). It gives the sign of the weak interaction at the unperturbed two-hole threshold. A bound-pair energy at fixed \(w\), finite-density phase selection and a Virasoro central charge require further calculations. The finite-volume algebra and spin-basis implementation were developed with GPT-6 Codex on 2026-12-07.

## Microscopic input and checkerboard threshold

Write \(b^\dagger=|1\rangle\langle0|\), \(n=b^\dagger b\), \(N=\sum_j n_j\). The strictly nearest-neighbour, one-site translation-invariant qubit Hamiltonian is

\[
H_{\rm mic}=U\sum_jn_jn_{j+1}+
\sum_j\big(\Delta b_j^\dagger b_{j+1}^\dagger+
w b_{j+1}^\dagger b_j+\mathrm{h.c.}\big)-\mu_{\rm bare}N .
\]

For \(U>0,\ |\Delta|/U\ll1,\ |w|,|\mu_{\rm bare}|=O(a)\), project onto the no-adjacent-particles space \(P\). After an additive constant and the shift \(\mu=\mu_{\rm bare}-3a\), its leading Hamiltonian is \(H_0+W(w)\), with \(t=a/2\) and

\[
\begin{aligned}
H_0&=P\sum_j[-t(b_{j+2}^\dagger b_j+\mathrm{h.c.})
             -a n_jn_{j+2}-(a/3)n_jn_{j+3}-\mu n_j]P,\\
W(w)&=P\sum_j(wb_{j+1}^\dagger b_j+\mathrm{h.c.})P .
\end{aligned}
\]

We use periodic spin boundary conditions and take \(\mu=-a\). Higher microscopic orders can change \(N\). The result below uses particle-number conservation of the displayed leading model. [Leading coefficients](../../codex/work_C173/PROOF.md) and [explicit next-order pair creation](../cusp_validation_20261109/PROOF.md).

Fix \(M\ge6\) and \(N=M-h\), with \(h=1,2\). At \(w=0\), a subspace with every particle on even sites carries the ferromagnetic Heisenberg chain on \(M\) sites. Its normalized zero-energy state \(|D_h\rangle\) is the equal superposition of the \(\binom Mh\) choices of holes in the even checkerboard. Translation by one physical site gives the odd-sublattice partner. The undoped checkerboards also have zero energy and \(W\) kills them.

To verify the intermediate-state gap, let \(G_s\) count cyclic spacings \(s\ge2\) between consecutive particles. The diagonal energy at \(\mu=-a\) is \(a(N-G_2-G_3/3)\). Each gap of length at least four allows two hops of length two, one from either end. Thus \(H_0\) equals \(t\) times the graph Laplacian of these hops plus the diagonal potential \((2a/3)G_3\). An occupied configuration meeting both sublattices has at least two odd spacings. The total excess length above spacing two is \(2h\le4\), so at least one odd spacing equals three. Every mixed-sublattice block therefore costs at least \(2a/3\). In either pure sublattice the hopping graph is connected, with \(G_3=0\). This proves that the two Dicke states exhaust the fixed-\(N\) kernel for \(h=1,2\).

## Finite-ring perturbation

One application of \(W\) to \(|D_h\rangle\) places one particle on an odd site \(2i+1\). Its two neighbouring even sites must both be empty. Each such configuration has exactly two pure even parents with amplitudes \(w,\bar w\). Its coefficient in \(W|D_h\rangle\) is \(2\operatorname{Re}w/\sqrt{\binom Mh}\). This argument applies for every \(h\) and proves that imaginary hopping kills every pure-sublattice Dicke state. For \(h=1,2\), at least four particles would have to change sublattice to reach the translated Dicke state, so the second-order effective matrix in the two-dimensional kernel is diagonal with equal entries.

For \(h=1\), the two forced vacancies are the only vacancies on the even sublattice. The odd particle creates two length-three spacings. No length-two hop is possible, so the intermediate energy is \(B=4a/3\) and

\[
\delta E_1=-4(\operatorname{Re}w)^2/B.
\]

For \(h=2\), one additional even vacancy lies at \(2(i+d)\), \(2\le d\le M-1\). Translation by two sites leaves the source invariant. In that momentum sector the relative-coordinate basis \(|d\rangle\) sums the \(M\) positions of the odd particle with normalization \(1/\sqrt M\). The source is

\[
W|D_2\rangle=2\operatorname{Re}w\sqrt{M/\binom M2}\sum_d|d\rangle.
\]

The extra vacancy moves with hopping \(-t\) between successive values of \(d\). At \(d=2\) the odd particle can hop right by two physical sites, giving \(d'=M-1\), and the reverse hop exists at \(M-1\). This closes a ring of \(n=M-2\) relative sites. In the interior there are two length-three spacings and \(M-5\) length-two spacings. At the two ends these counts become one and \(M-4\). Thus the intermediate Hamiltonian is

\[
K=K_f-u(|2\rangle\langle2|+|M-1\rangle\langle M-1|),\qquad
K_f=(7a/3)I-t(S+S^\dagger),\qquad u=2a/3 ,
\]

where \(S\) shifts the \(n\)-site relative ring. Its free uniform vector has eigenvalue \(B=7a/3-2t=4a/3\). Write \(\mathbf 1\) for the unnormalized vector of ones and \(G_+(n)=\langle2|K_f^{-1}|2\rangle+\langle2|K_f^{-1}|M-1\rangle\). The inverse update for the two equal adjacent defects, in their symmetric channel, gives

\[
\begin{aligned}
\langle\mathbf1|K^{-1}|\mathbf1\rangle
   &=\frac n B+C_n,\qquad C_n=\frac{2u}{B^2[1-uG_+(n)]},\\
G_+(n)&=\frac1n\sum_{q=2\pi j/n,\ j=0}^{n-1}
                   \frac{1+\cos q}{7a/3-2t\cos q},\\
\delta E_2&=-\frac{8(\operatorname{Re}w)^2}{M-1}\left[\frac{M-2}B+C_n\right].
\end{aligned}
\]

In the limit, the free onsite Green function is \(G_0=[(7a/3)^2-4t^2]^{-1/2}=3/(a\sqrt{40})\). Its neighbour satisfies \(2tG_1=(7a/3)G_0-1\), so \(G_+(\infty)=(\sqrt{5/2}-1)/a\). Substitution yields \(C_\infty-1/B=3\sqrt{10}/(20a)\), proving (1).

## A conditioned microscopic spin flip

The strict nearest-neighbour perturbation \(\lambda\sum_j(n_{j-1}-n_{j+1})X_j\) changes this calculation. For real \(\lambda,\Delta\), the leading reduction shifts the distance-two repulsion by \(\delta=2\lambda^2/U\) and generates \(g\sum_j(n_{j+2}-n_{j-2})X_j\), where \(g=\Delta\lambda/U\) and \(g^2=t\delta\). Its induced ordinary hopping and field can be compensated microscopically. [Coefficient derivation and full-spin checks](../cusp_validation_20261109/FACILITATED_REPAIR.md).

**[proved for a pure sublattice of the leading model]** Tune the net \(w=0\) and \(\mu=-a+2\delta\), including the compensated field shift. Each pure sublattice is invariant because the flip of an opposite-sublattice spin has vanishing coefficient. Let \(m_i=1-n_{2i}\) count holes on the even leg, and take \(|1\rangle\) to mean a hole on that leg. After adding the constant \(M\delta\), its exact Hamiltonian is

\[
\begin{aligned}
H_{\rm leg}={}&\sum_i\{t\,|10-01\rangle\langle10-01|_{i,i+1}
  +\delta m_i m_{i+1}+g(m_iX_{i+1}-X_i m_{i+1})\}\\
={}&\sum_i|\phi\rangle\langle\phi|_{i,i+1},\qquad
|\phi\rangle=\sqrt t(|10\rangle-|01\rangle)+(g/\sqrt t)|11\rangle .
\end{aligned}
\]

Here \(|10-01\rangle=|10\rangle-|01\rangle\). The flip term also annihilates each Dicke vector of fixed hole number. The amplitude on any configuration after one creation or deletion is proportional to the cyclic sum of \(m_i(m_{i-1}-m_{i+1})\), or the same sum with \(m_i\) replaced by \(1-m_i\). Both vanish. Thus on finite rings the first-order contribution of the repulsion to \((M-1)(E_2-2E_1+E_0)\) is \(2\delta\), while an insertion of the compulsory flip on either unperturbed Dicke vector gives zero. This is a fixed-size perturbative matrix element. At \(g\ne0\), hole number is no longer a quantum number.

At the tuned field and \(g\ne0\), this periodic positive parent has exactly two independent zero states on the chosen leg, the hole vacuum and the uniform one-hole state. For a direct proof, let \(k\) be the largest number of holes with a nonzero amplitude in a ground vector. The bond constraints with \(k-1\) spectator holes force all \(k\)-hole amplitudes to equal a common value \(A\), since adjacent \(01\leftrightarrow10\) swaps connect the fixed-\(k\) configurations. If \(k\ge2\), sum the bond constraints with \(k-2\) spectator holes over all bonds and spectator choices. The difference of the two terms with \(k-1\) holes sums to zero, because every cyclic word has equally many \(01\) and \(10\) bonds. The remaining term is \((g/\sqrt t)M\binom{M-2}{k-2}A\), which forces \(A=0\). This contradiction gives \(k\le1\), and the two stated zero states satisfy every bond constraint.

A one-hole plane wave of momentum \(2\pi/M\) is orthogonal to this kernel and has expectation \(2t[1-\cos(2\pi/M)]\). The positive gap in the leg is therefore at most \(O(M^{-2})\) at this tuned point. The certificate concerns the pure-leg saturation point. Determining the global ground sector and a conformal liquid after including the other sublattice, detuning the field or hopping, and restoring higher microscopic orders remains open.

## Reproduction

Run from the repository root with NumPy and SciPy installed. Runtime was about 0.1 s on one CPU thread.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 contrib/qubit_strict_doubling_20261207/check_neel_holes.py
```

The script builds the physical occupation states reached by one nearest-neighbour hop, constructs their full \(H_0\), and solves its linear system. It compares both shifts with the finite-ring Green function, diagonalizes the entire fixed-\(N\) block on twelve physical sites at \(w/a=10^{-3}\), and checks the conditional rank-one identity and kernel in all \(2^6\) states of a six-site leg. In units \(a=\operatorname{Re}w=1\), the scaled second-order interaction is \(-3.794955781,-3.794733321,-3.794733192\) at \(M=10,15,24\), respectively.
