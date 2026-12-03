# Six-mode exclusions with unrestricted imaginary swaps

**[Proved, seven-bit leading band.]** Around the shortened five-mode input, allow the carrier mass $a$ to move by $0.00005$ in either direction, each of $(\mu,\eta,\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R)$ to move independently by $0.0002$, and both imaginary swaps to range over $\mathbb R^2$. The original unbiased seven-bit symbol has fewer than twelve unit-circle roots, counted with multiplicity, throughout this set. A six-mode retuning must leave at least one of these five real intervals. [Shortened five-mode input](../witnesses/five_modes.json) · [Box certificate](five_mode_phase_box.json)

Fixing the mass and the four real controls of any of the six unshortened seven-bit five-mode witnesses also excludes twelve roots for arbitrary imaginary swaps. The same conclusion holds at both originally inherited six-bit real tuples after increasing the clock to seven bits. [New seven-bit witnesses](../witnesses/phase_lifts.json) · [Lower-mass inherited literals](../../d7_larger_n_20261129/audit/input_n6_chiral.json) · [Higher-mass inherited literals](../../d7_larger_n_20261129/audit/input_n6_high_mass.json)

## A necessary condition in the full complex family

Write $\det h(z)=\sum_{q=-7}^7F_qz^q$, where $F_{-q}=\overline{F_q}$ and $F_7=\det T\ne0$. Let $A_j=F_{7-j}/F_7$. If $z^7\det h(z)$ has at least twelve unit roots, then

$$
 |A_j|\le {12\choose j-1}|A_1|+
 12{12\choose j-1}-{12\choose j}+{12\choose j-2},
 \qquad 2\le j\le7.
$$

To see this, choose twelve unit roots $U$ counting multiplicity. The product $\gamma$ of the remaining two roots has unit modulus because the constant and leading coefficients of the Bloch polynomial have equal absolute value. Write $e_j$ for the elementary symmetric functions of $U$, and $E_j=(-1)^jA_j$ for the elementary symmetric functions of all fourteen roots. Expanding by the two remaining roots gives

$$
 E_j=E_1e_{j-1}-(e_1e_{j-1}-e_j)+\gamma e_{j-2}.
$$

Every coefficient of $e_1e_{j-1}-e_j$ is nonnegative, since each square-free monomial in $e_j$ occurs $j$ times in the product. Evaluating at twelve ones bounds its absolute value on the torus by $12\binom{12}{j-1}-\binom{12}{j}$. The other elementary symmetric functions have the usual binomial bounds. The argument allows fourteen unit roots as well. The six multiplier pairs $(A,B)$ in $|F_{7-j}|\le A|F_6|+B|F_7|$ are $(12,79),(66,584),(220,2211),(495,5368),(792,9075),(924,11088)$.

## Excluding the whole plane

Set $X=T^{-1}M$, $Y=T^{-1}T^t$. The $A_j$ are the coefficients of $u^j$ in $\det(I+uX+u^2Y)$. With $t_r=\operatorname{tr}X^r$, the first three are

$$
 A_1=t_1,\qquad
 A_2=\operatorname{tr}Y+(t_1^2-t_2)/2,\qquad
 A_3=t_1\operatorname{tr}Y-\operatorname{tr}(XY)
     +(t_1^3-3t_1t_2+2t_3)/6.
$$

The degree of $A_j$ in the two imaginary swaps is at most $j$, and simultaneous negation of these swaps conjugates $A_j$. Set $s=\operatorname{Im}\kappa_L$ and $v=\operatorname{Im}\kappa_R-\alpha s$. The linear function $\operatorname{Im}A_2$ has a nonzero right-swap coefficient, so $\alpha$ can be chosen exactly to give

$$
 A_1=a_1+i(ps+qv),\qquad
 \operatorname{Im}A_2=cv,\qquad
 \operatorname{Re}A_2=a_2+b_{ss}s^2+b_{sv}sv+b_{vv}v^2 .
$$

Put $x=|s|$. In both cases $|c|>12|q|$. The $j=2$ inequality implies $|v|\le u_0+u_1 x$ with $u_0=(12|a_1|+79)/(|c|-12|q|)$ and $u_1=12|p|/(|c|-12|q|)$. Hence

$$
 |a_2+b_{ss}x^2|\le e_0+e_1x+e_2x^2 .
$$

Here the nonnegative $e_i$ are the coefficients of
$12(|a_1|+|p|x+|q|(u_0+u_1x))+79+|b_{sv}|x(u_0+u_1x)+|b_{vv}|(u_0+u_1x)^2$.
The checker encloses every coefficient from the physical transfer, using 768-bit Arb arithmetic.

- At $a=2.56652544818\ldots$, both $a_2$ and $b_{ss}$ are negative. The required quadratic inequality is $d_2x^2-e_1x+d_0\le0$ with $d_2=-b_{ss}-e_2>0$ and $d_0=-a_2-e_0>0$. The verified ratio $e_1^2/(4d_0d_2)<4.985\times10^{-9}$ rules it out for every real $x$.
- At $a=2.036580773717873$, the two sides of the absolute-value inequality force $0.03908<x<0.03912$ and $|v|<5.7\times10^{-7}$, with $\alpha\simeq-0.47011179395$. To verify the lower endpoint the checker bounds the increasing polynomial $(b_{ss}+e_2)x^2+e_1x+a_2+e_0$. At the upper endpoint it verifies positivity and positive derivative of the convex polynomial $(b_{ss}-e_2)x^2-e_1x+a_2-e_0$. The real part of $A_3$ is also a constant plus a quadratic in $(s,v)$. On the two remaining strips, interval evaluation gives $|\operatorname{Re}A_3|/(66|A_1|+584)>598\,566\,435$. This violates the $j=3$ necessary condition.
- All six new five-mode witnesses fall under the same-sign quadratic case. In the order of the saved phase lifts, the upper bounds on $e_1^2/(4d_0d_2)$ are $4.934\times10^{-8},1.848\times10^{-10},2.567\times10^{-9},1.456\times10^{-9},2.174\times10^{-9},1.197\times10^{-9}$. The shortened witness passes with a ratio below $4.934\times10^{-8}$. [Seven plane certificates](five_mode_phase_planes.json)

## Extending the result to a box

The real control variables occur linearly in $M$. The first harmonic ratio $A_1$ is linear in these variables and $A_2$ is quadratic. Expand both in the four *displacements* from the shortened input, retaining the full quadratic coefficients of both imaginary swaps. Write $D=\det T$ and $G$ for each resulting numerator before division by $D$. Each $G$ is holomorphic in complex carrier mass on the disk $|a-a_0|\le R=0.002$, with $a_0=1.88619$. Indeed the fixed square-grid resolvent has norm at most $[2(a_0-2\cos(\pi/9)-R)]^{-1}$ on that disk. Its two source restrictions have norms bounded by the same quantity, giving $\|T\|\le K=2[2(a_0-2\cos(\pi/9)-R)]^{-3}$.

For a uniform numerator bound, let $H$ bound the spectral norms of the center onsite and the six real matrix generators, removing the explicit $i$ from the two skew generators. Their absolute-value matrices are symmetric, so the maximum row sum of each bounds its norm. Each $G$ is a top Laurent coefficient or a linear combination of at most four such coefficients with onsite matrices consisting of at most two generators. On the unit Bloch circle, the determinant magnitude is at most $(2K+2H)^7$. Hence $U=8(2K+2H)^7$ bounds all $G$ and $D$ on the outer mass disk. These polynomial coefficients extend holomorphically through any zero of $D$.

To enclose $G/D$ on a smaller **real** mass interval of radius $r=0.00005$, take $f=G-(G(a_0)/D(a_0))D$. It vanishes at $a_0$. Sample the 80 exact roots of unity on the mass circle of radius $S=0.0001$ using complex Arb enclosures. Reality of the generator matrices supplies the conjugate half. If $M$ bounds the largest sample magnitude and $U_f$ bounds $|f|$ on the outer disk, then with $u=r/S$, $v=S/R$, $w=r/R$,

$$
 \sup_{|a-a_0|\le r}|f(a)|\le
 M\frac{u}{1-u}+U_f\left(\frac{v^{80}}{1-v^{80}}\frac{w}{1-w}+\frac{w^{80}}{1-w}\right).
$$

For a proof, expand $f(a_0+t)=\sum c_jt^j$. The discrete Fourier coefficient at each $1\le j<80$ is $c_jS^j+\sum_{l\ge1}c_{j+80l}S^{j+80l}$. Its absolute value is at most $M$, and Cauchy's $|c_j|\le U_f/R^j$ bounds the alias terms. Multiply by $u^j$, sum these terms, and apply the Cauchy bound directly to $j\ge80$. The same estimate on $D-D(a_0)$ gives a positive lower bound for $|D|$ on the real mass interval, using the outer bound $U$ for the positive-order coefficients of $D$. The quotient's deviation from its center is therefore bounded by the displayed estimate divided by this lower bound. [Mass and control interval verifier](phase_box.py)

Inserting these coefficient enclosures into the exact linear and quadratic real-control expansions covers every combination of four displacements of magnitude at most $0.0002$. The second-harmonic test throughout the box yields $d_0>1.40\times10^{11}$, $d_2>4.07\times10^{13}$ and $e_1^2/(4d_0d_2)<3.782\times10^{-7}$. This proves the unrestricted-phase exclusion at every point of the box. [Enclosed quantities](five_mode_phase_box.json)

OpenAI Codex (GPT-6) derived the inequalities and ran the calculations. The point calibration independently compares determinant interpolation and a Laurent transform with the matrix-trace formulas. From this directory, run the following commands. [Phase verification](phase_exclusion.py) · [Pointwise harmonic verifier](harmonic_test.py)

```sh
python calibrate.py
python phase_exclusion.py
python phase_exclusion.py ../witnesses/five_modes.json ../witnesses/phase_lifts.json
python phase_box.py ../witnesses/five_modes.json --mass-radius 0.00005 --real-radius 0.0002
```
