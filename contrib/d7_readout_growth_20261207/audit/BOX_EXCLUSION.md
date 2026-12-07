# Two six-bit exclusions with unrestricted readout and swap phases

**[Proved, finite leading symbol.]** At each of the two archived five-pair masses below, the six-bit WR1 symbol has fewer than twelve unit roots, counted with multiplicity, for every real WR1 coefficient and both unrestricted imaginary swaps. Each of the four real controls $(\mu,\eta,\mathrm{Re}\,\kappa_L,\mathrm{Re}\,\kappa_R)$ varies independently within the listed absolute halfwidth of the old point. All controls use the common leading physical energy unit $\tau=\lambda^2 g^2 w_0^2$.

| Original six-bit point | Four-control halfwidth | Certified lower bound for $\lvert\mathrm{Re}\,A_2\rvert$ under the necessary constraints |
|---|---:|---:|
| [Lower-mass point](../../d7_larger_n_20261129/audit/input_n6_chiral.json), mass 2.036580773717873 | 0.0001 | 893,535,961 |
| [Higher-mass point](../../d7_larger_n_20261129/audit/input_n6_high_mass.json), mass 2.566525448184204… | 0.000001 | 6,628,080,112 |

Write $A_j=F_{6-j}/F_6$ for the normalized Laurent coefficients of the orthonormal symbol. As a degree-twelve Bloch polynomial with leading coefficient $\det(T)\ne0$, twelve unit roots require $|A_1|\le12$ and $|A_2|\le66$. For $X=T^{-1}M=R+iI$ and $Y=T^{-1}T^{\mathsf T}$, direct expansion of $\det(1+tX+t^2Y)$ gives

$$
A_1=\operatorname{tr}(R)+i\operatorname{tr}(I),\qquad
A_2=\operatorname{tr}(Y)+\big[(\operatorname{tr}X)^2-\operatorname{tr}(X^2)\big]/2.
$$

Let $G_j$ be $T^{-1}$ times the four real control generators and let $W$ be $T^{-1}$ times the WR1 profile. Multiplying the real antisymmetric LL and RR generators by $T^{-1}$ gives $L,B$. Remove their Hermitian prefactor $i$ throughout these definitions. The two nonzero trace denominators are enclosed in the certificates. With $x_j$ the four real controls, $u=\mathrm{Re}\,A_1,$ $v=\mathrm{Im}\,A_1$ and $s=\mathrm{Im}\,\kappa_L$, exactly eliminating $\zeta$ and $\mathrm{Im}\,\kappa_R$ gives

$$
 Z=W/\operatorname{tr}W,\quad R=\sum_j x_j(G_j-\operatorname{tr}(G_j)Z)+uZ,\quad
 E=B/\operatorname{tr}B,\quad D=L-\operatorname{tr}(L)E,\quad I=sD+vE .
$$

In particular $\mathrm{Im}\,A_2=v(u-\operatorname{tr}(RE))-s\operatorname{tr}(RD)$. The checker verifies $|\operatorname{tr}(RD)|>0$ throughout each real box for $|u|\le12$. With $|v|\le12$ and $|\mathrm{Im}\,A_2|\le66$, the identity bounds $s$. Inserting that interval into the real second harmonic gives the displayed contradictions. To retain cancellations, the checker computes each trace product of fixed matrices before introducing interval displacements. The complete 512-bit enclosures use the square-grid physical solve and the exact six-bit clock profile over $\mathbb Q(\sqrt 2)$. [Lower-mass enclosure](anchor_low.json) · [Higher-mass enclosure](anchor_high.json) · [Verifier](harmonic_box.py)

The physical profile check enumerates every clock position and payload word and compares occupation and oriented exchange operators with their full-Fock matrices. WR1 reads the bit immediately after the head. A neighbouring cell starts with L0, L1 or W, so the projector has zero matrix elements across a cell boundary. The counts checked are 448 six-bit clock words and 1,024 seven-bit clock words. [Full-Fock source](physical_wr1.py) · [Projected entries](full_fock.json)

From this directory one can reproduce the outputs with Python and python-flint 0.9.0.

```sh
python physical_wr1.py > full_fock.json
python harmonic_box.py ../../d7_larger_n_20261129/audit/input_n6_chiral.json --radius .0001 -o anchor_low.json
python harmonic_box.py ../../d7_larger_n_20261129/audit/input_n6_high_mass.json --radius .000001 -o anchor_high.json
```
