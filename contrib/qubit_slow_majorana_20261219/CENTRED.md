# Centring the bond before comparing the regular energy

**[Proved.]** Work on the qubit line under the assumptions
of [(153)](CUTOFFS.md) and use the same measured sample
of $N\sim\lambda^8$ sites. Let $t_N=\sqrt{d_N}+\lambda^{-1}$
and take $\varepsilon_s$ of [(145)](BALANCED.md). Then
$$
 \begin{split}
 \left|\frac{e(g,h)+s-\gamma E(\tau)}{p^2}
                  + C_{\rm alt}(\tau)+C_{\rm fl}(\tau)\right|
       &\le C t_N,\\
             \varepsilon_s^2&\le C t_N/\lambda .
 \end{split}                                                    \tag{167}
$$
The latter estimate also holds for the squares of all
sign errors in (121). This removes the factor $1+\log\lambda$
multiplying $t_N$ in the cutoff argument. In particular
the error in the second energy coefficient is now
$O((1+\log\lambda)/\lambda)$ by (154).

## A weighted comparison in the measured sample

Use the antiperiodic slow ring. Bonds include the seam
sign and as a sequence are periodic. Work in either
normalized measured sign $\sigma$ averaged over even
translations. Write $\xi$ for its state vector in a
purification and $\omega$ for its free detuned vacuum.
Put $m_j=\omega(B_j)=b_0+\sigma(-1)^j d_0$,
$\widetilde B_j=B_j-m_j$ and
$L=1+\log\lambda$. The finite-ring parameters satisfy
$|b_0-b_*(\tau)|+|d_0-d_*(\tau)|\le C/N$
by the uniform variation estimate in
[the folded grid comparison](CROSSOVER.md).

Let $K$ be the positive circulant matrix with
multipliers $D^\eta(q)$ from (156) on periodic
momenta, $\eta=\lambda^{-3}$. Then $\|K\|\le CL$
and $N^{-1}\operatorname{tr}K^2\le C$ by (40),
summing the squared logarithm on dyadic shells.
For a list of operators $T_j$ write
$$
 [T,K]_\varphi=\frac1N\sum_{j,k} K_{jk}
                               \varphi(T_j^*T_k).
$$
Here the brackets denote a quadratic form. We claim
$$
       |[\widetilde B,K]_\varphi-[\widetilde B,K]_\omega|
                                    \le C(\sqrt{d_N}+L d_N).   \tag{168}
$$

Let $T_j$ be the pure two-creator part of $\widetilde B_j$
and write $\widetilde B_j\xi=T_j\xi+E_j$. Each remaining
term has an annihilator on the right, so
$N^{-1}\sum\|E_j\|^2\le C d_N$ by (110) in the
detuned ring. For either $A=K$ or $K^2$,
$$
              |[T,A]_\varphi-[T,A]_\omega|
                                   \le C\|A\| d_N .            \tag{169}
$$
Indeed commute $T_j^*$ past $T_k$. The reversed
expectation has Gram bound $C d_N$ from the annihilators
on both vectors. In the commutator the scalar is exactly
the vacuum term. The remaining cross contractions
multiply a normal one-creator, one-annihilator
expectation and again have Gram bound $C d_N$.
Use [(111)](GRAM.md) and test on the normalized
constant vector. Also $[T,K^2]_\omega\le C$ since
the Gram matrix of $T_j$ on the vacuum has bounded
operator norm. This follows by writing the two-creation
tensor with shifted basis vectors before projection
and antisymmetrization, exactly as for (165).
Thus in the direct sum with normalized norm the list
$K(T_j\xi)_j$ has bounded norm by (169) and (154).
The two cross terms with $E$ now cost $O(\sqrt{d_N})$
by Cauchy–Schwarz, leaving $O(Ld_N)$ for the
$E$ square. This proves (168).

## The staggered scalar to first order

Write $\bar b=N^{-1}\sum_j\varphi(B_j)$ and
$\bar d=\sigma N^{-1}\sum_j(-1)^j\varphi(B_j)$.
The difference between the ring expectation and
the reference minimum of $\sum(\tau-\sigma z(-1)^j)B_j$,
per site, satisfies
$$
           0\le\tau(\bar b-b_0)-z(\bar d-d_0)\le C d_N
$$
by bounded excitation energies. Recall $z=2d_*(\tau)/\pi$.
Since $D^\eta(0)=0$, expanding the quadratic form
before centring gives exactly
$$
 [B,K]_\varphi-[\widetilde B,K]_\varphi
                  =D^\eta(\pi)(d_0^2+2d_0(\bar d-d_0)).
$$
The factor in parentheses equals
$\pi(\tau\bar b-E(\tau))+O(d_N+1/N)$ by (14) and
the energy inequality. In particular the term
linear in the shift of the staggered mean is
included in the coefficient multiplying the
large logarithm.

Now average with the actual outcome probabilities.
The mean of $\bar b$ equals the physical
$\langle B_0\rangle$ up to $O(1/N)$ by measurement
completeness and the seam. The averaged uncentred
quadratic form equals $\int D^\eta\,d\nu$ up to
$O(\lambda^{-2})$. To see this, expand the continuous
kernel in Fourier coefficients as in (156), truncating
at $|r|\le\lambda^5$ before restriction to the grid.
The absolute tail is $O(\lambda^{-2})$, and each
retained coefficient tests the mean displaced product
with seam error $O((1+|r|)/N)$. Summing with the
$C/|r|$ bound suffices. The vacuum centred form
likewise equals $C_{\rm fl}(\tau)+O(\lambda^{-2})$
by the same argument with the grid error in (155)
and the bounded connected density. Since $L d_N=O(t_N)$
by (154), (168) proves
$$
               \int D^\eta\,d\nu
                    = D_0(\pi-\eta) w_*+C_{\rm fl}(\tau)+O(t_N).
                                                                    \tag{170}
$$

This was the only use of the larger $B=L t_N$ in
[(157)–(160)](CUTOFFS.md#reusing-the-deficit-at-a-lower-cutoff).
In fact $\eta^{4/9}$, the trial error in (119) and
the cost of changing $\sqrt{w_*}$ to $d_*(\tau)$ in
the finite coefficient are all $O(t_N)$ by (155).
The integrated multiplier estimate there requires
only $t_N\ge1/\lambda$. Repeat those bounds with
$B=t_N$ to conclude (167).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
