# The inert-wall transfer at large transit penalty

**[Proved for the prescribed two-walker paths.]** At fixed cell size $n\ge2$, let $m=n-1$. Assume inert walls, independent identical real walkers, positive hopping amplitudes $w,w_t$, and a positive-definite bare spine Hamiltonian $h_s$. The leading transfer satisfies

$$
T(D)=-\left(\frac{w_t}{D}\right)^{2m}\big[\Gamma+O_n(D^{-1})\big],\qquad \Gamma>0 .
$$

The constants can depend on the hoppings and the bare spine gap. The result gives $2m$ Fermi momenta counted with multiplicity for suitable weak backgrounds. The published eight finite examples have simple roots and distinct unordered pair sums, including doubles. A general proof of pair-sum separation at arbitrary $n$ remains open. This analysis assumes that a wall stays inert even during virtual transitions and that the port creates a pair across it. Implementing those assumptions in a one-site translation-invariant seven-state nearest-neighbour Hamiltonian is a separate physical step. [Source model, §§3–5](../../small_d_unbounded_20261130/README.md)

## Proof of the large-$D$ limit

The one-particle path has $m$ tooth sites with diagonal $D+\Delta$ and hopping $-w_t$, followed by $n$ spine sites with diagonal $\Delta$ and hopping $-w$. The tooth meets the root $r$ of the spine by a bond $-w_t$. Write $G^D(z)=(z+h_D)^{-1}$. For a conversion site $a$ in the spine, elimination of the tooth gives

$$
G^D_{\mathrm{tip},a}(z)=b_D(z)G^D_{r,a}(z),\qquad
b_D(z)=\frac{w_t^m}{\det(z+h_{\mathrm{tooth}})} .
$$

The numerator is the cofactor between the two endpoints of the tooth times the hopping into the root. The spine resolvent is

$$
G^D_{ss}(z)=\left(z+h_s-w_t^2 (z+h_{\mathrm{tooth}})^{-1}_{m,m}|r\rangle\langle r|\right)^{-1},
$$

where $m$ labels the tooth site next to the root. Put $z=i\omega$. The self-energy has norm $O_n(D^{-1})$ uniformly in frequency. The bare spine resolvent has norm at most $C_n/(1+|\omega|)$. The resolvent identity and a convergent Neumann series therefore bound the dressed spine resolvent by the same form and its difference from the bare resolvent by $C_n/[D(1+|\omega|)^2]$ for sufficiently large $D$.

If $D+\delta_j$ are the tooth eigenvalues, then

$$
B_D(\omega)=\frac{b_D(i\omega)}{(w_t/D)^m}
=\prod_{j=1}^m\frac{D}{D+\delta_j+i\omega}.
$$

Each factor is bounded for all real $\omega$, uniformly in large $D$. Subtracting one from each factor and telescoping the product gives
$|B_D^2-1|\le C_n(1+|\omega|)/D$.

Let $f_{x,a}$ be the convolution of the two heat-kernel entries for going from $x$ to $a$ and returning. Its Laplace transform is $G^D_{x,a}(z)^2$. The leading $-T_{ab}$ is the time integral of $f_{\mathrm{tip},a} f_{r,b}$. This follows by differentiating the two-walker endpoint resolvent once in each walker's potential at its conversion site. Its two insertion orders are transposes and give the factor of two in the original transfer formula.

By Parseval, the rescaled $-T_{ab}$ is

$$
\frac1{2\pi}\int_{-\infty}^{\infty}
\overline{B_D(\omega)^2 G^D_{r,a}(i\omega)^2}\, G^D_{r,b}(i\omega)^2\,d\omega .
$$

Replacing $B_D^2$ by one and the two spine resolvents by the bare ones incurs an absolute integrand error bounded by $C_n/[D(1+|\omega|)^3]$. This proves the expansion in any fixed-size matrix norm. The limit is the real Gram matrix of the bare-spine loop functions. At distance $a=1,\ldots,m$ the first nonzero term of the loop function is $w^{2a}t^{2a+1}/(2a+1)!$, by the unique shortest path. These distinct powers imply linear independence and strict positive definiteness.

## Spectral flow and the spectator

Write $S=(T+T^t)/2$. For $D$ sufficiently large at each fixed $n$, $S<0$. On the $m$ active bits, a Hermitian background $M_{\rm eff}$ with $\|M_{\rm eff}\|<2\lambda_{\min}(-S)$ makes $H(0)<0<H(\pi)=H(-\pi)$. The change in inertia forces at least $m$ determinant zeros counted with multiplicity on each half-circle. The Laurent determinant has degree at most $m$ in either direction. It therefore has precisely $2m$ roots counting multiplicity. Several crossings may occur at one momentum.

The finite certificates use a padded $n\times n$ symbol whose last bit has no hopping between cells. Its onsite energy is $\mu$ and the column coupling it to the active bits is $b$. For $\mu\ne0$,

$$
\det H_{\rm full}(k)=\mu\det\left(M_{aa}-bb^\dagger/\mu+e^{ik}T+e^{-ik}T^t\right).
$$

Thus the inequality applies to $M_{\rm eff}=M_{aa}-bb^\dagger/\mu$. A uniform chemical potential $0<\mu<2\lambda_{\min}(-S)$ with zero exchange already gives the multiplicity count on the padded symbol. An arbitrarily small padded background by itself need not give this count. For $n=2$ and exchange $b=\kappa r_0$, the determinant is $\mu^2+2\mu T\cos k-|b|^2$. It is strictly negative at every $k$ for $\mu=0$, $b\ne0$. Choosing $b=\epsilon$ and $\mu=\epsilon^3$ in fixed energy units gives the same strict sign with a positive spectator energy for all sufficiently small $\epsilon>0$.

## Independent finite certificates

The script reconstructs each rational transfer from one-body tridiagonal cofactors. The squared cofactors of the tip-to-site and root-to-site resolvents are the loop numerators. Their common denominator is $q(z)=\det(z+h_D)^2$. The companion Lyapunov equation computes the integral of their product exactly. This uses a different transfer construction from the published two-coordinate banded solver. [Companion Gram identity](../../d7_all_n_20261129/COMPANION.md)

At each stored input the script checks strict positivity of the bare Gram and of $-T-T^t$ by rational leading principal minors. Arb at 384 bits encloses the physical clock probabilities, the full padded determinant at both rational endpoints of each stored bracket, and all pair-product chords. Each bracket has a sign change. Their disjointness and the $2m$ degree bound imply that all roots are simple. Directly bounding $2|\sin((k_a+k_b-k_c-k_d)/2)|$ avoids reducing angles modulo $2\pi$.

| $n$ | Simple roots | Distinct pair sums | Certified minimum chord, rounded down |
|---:|---:|---:|---:|
| 3 | 4 | 10 | 0.003924 |
| 4 | 6 | 21 | 0.001685 |
| 5 | 8 | 36 | 0.001273 |
| 6 | 10 | 55 | 0.000335 |
| 7 | 12 | 78 | 0.000618 |
| 8 | 14 | 105 | 0.000065 |
| 9 | 16 | 136 | 0.000201 |
| 10 | 18 | 171 | 0.000073 |

Run from the repository root with Python 3 and `python-flint` (tested with 0.9.0). The eight checks took under one second locally. The bare and finite-$D$ rational transfers also agreed entry by entry with the published solver for $n=3,4,5$. This is an independent Codex AI derivation and computational check.

```sh
python3 contrib/d7_obstruction_audit_20261203/inert/check_band.py
```
