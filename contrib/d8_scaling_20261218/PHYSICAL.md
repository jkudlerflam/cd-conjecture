# From the physical bond to two simultaneous limits

Use the hypotheses of [the main statement](README.md). All constants
are for fixed $n$ and fixed band parameters. Set $\epsilon=t^2$ and
$\tau=t^{12}$. Here $H$ denotes the leading spin code in units of $\tau$,
including its number field and exchange. Use $e_\infty,E_J$ of
[the free-sea estimate](ENERGY.md).

## Operator and thermal bounds

In the selected sector apply [the local rotations](../d8_microscopic_matching_20261207/NORMAL_FORM.md)
and [the next compression](../d8_cubic_20261218/README.md). Put
$H_c=H+V$ where $V=t^2 V_4+t^3 V_5$ consists of the two-cell order-14
return and the order-15 field, in their respective coefficient units.
The scalar of the order-14 return can stay in $V_4$. Put the cubic
scalar into $s(t)$ along with the scalar of NORMAL_FORM.
These are fixed-range, charge-neutral spin operators. Write
$v_\infty$ for the free expectation per cell of $V$ and put

$$
 e_{\rm ref}=s(t)+\tau(e_\infty+v_\infty).
$$

The following bounds are on the full selected Hilbert space. Let
$D_i=1-Z_i$ indicate a cell outside the code and
$D=\sum_i D_i$. Use hats for extending a local code term by zero
outside its support's code. With $H'$ the rotated microscopic Hamiltonian,

$$
 \begin{split}
 H'&\ge Js(t)+\tau\widehat H_c+c\lambda D-CJ\tau\epsilon^2,\\
 \| ZH'Z-(Js(t)+\tau H_c)|_Z\|&\le CJ\tau\epsilon^2 ,
 \end{split}                                                     \tag{1}
$$

where $c>0$ is fixed, $Z=\prod_i Z_i$, and the second formula uses
the code identification. To see this, the decoupled terms dominate
$\Delta\sum q_i+a_p\lambda\sum f_i$ with the notation of
[the Gibbs proof](../d8_gibbs_walls_20261218/README.md). The
$O(\lambda)$ carrier terms annihilate the local data block and cost
$C\lambda\sum q_i$ in the lower form. The $O(\lambda^2)$ pin remainder
annihilates the pinned block and costs $C\lambda^2 D$. Pinch each
remaining $O(t^{15})$ term on its labelled support $X$ into code,
complement and off-diagonal parts. The complement costs $Ct^{15}D$.
For the cross terms use

$$
 2\sum_X \|R_X\|\sqrt{\langle 1-Z_X\rangle}
 \le C t^{15}\sqrt{J\langle D\rangle}
 \le (a_p\lambda/8)\langle D\rangle + CJ t^{25}.
$$

The first inequality uses $1-Z_X\le\sum_{i\in X}D_i$ and the local
interaction norm. For the code parts first pass from each zero extension to the unital
pullback under the tensor-product
[cell decoder](../d8_microscopic_matching_20261207/LOW_ENERGY.md).
The two extensions agree on the local code, are block diagonal there,
and have norms bounded by the local norm. Thus the cost is at most
$C\tau D$ for all terms from order 12 on, including
order-15 scalar contributions supported on the local code. This allows
regrouping compressed terms even when their original labels differ.
The residual compression error including higher returns is
$O(Jt^{16})$ and the unital pullback is contractive. Here
$t^{16}=\tau\epsilon^2$. This proves (1) with the decoder extension,
and passing back to $\widehat H_c$ costs at most another $C\tau D$.
Both versions therefore hold after reducing $c$ at small $t$.

Denote by $f_*$ and $f_c$ the respective finite-ring free energies
per cell, using the latter in band units. Set $\theta=T/\tau$.
By compression for the upper bound and (1) for the lower,

$$
 -C\tau\epsilon^2-T\log(1+8^b e^{-c'\lambda/T})
 \le f_*(T)-s(t)-\tau f_c(\theta)
 \le C\tau\epsilon^2 .                                         \tag{2}
$$

Indeed the lower comparison in (1) is block diagonal in the set $S$
of cells outside the code. Dropping all touching code terms changes
the full code by at most $C|S|$ in band units. Tensoring the remaining
code by free code factors at $S$ thus compares its partition function
to the original, with the ratio of defect-to-code dimensions at most
$8^{b|S|}$. The resulting cost per defect still exceeds $c'\lambda$
for some $c'>0$. Summing all $S$ gives (2). This argument uses actual
spin traces, including the correct parity constraints at the seam.

As $T\downarrow0$, (2) and the energy lemma give

$$
 |E_*(J)/J-e_{\rm ref}|
 \le C\tau(\epsilon^2+J^{-2}).
                                                               \tag{3}
$$

Let $\rho$ be any selected ground state, rotated and then decoded.
Insert the lower bound with the decoder into the same comparison,
use (4) of [ENERGY](ENERGY.md) at $\alpha=1/2$, and compare to the
upper trial in (3). In the notation of that lemma we obtain

$$
 q_\rho+\frac{\lambda}{\tau J}\langle D\rangle_{\rm rotated}
   \le C(\epsilon^2+J^{-2}),\qquad
 d_\rho\le C(\epsilon+J^{-1}).                                \tag{4}
$$

Only the expectation of a code observable uses the decoded state.
In particular the decoded charge density differs from the free filling
by $O(\epsilon+1/J)$. The physical charge has the same error in payload
units since the rotations conserve charge and its discrepancy from the
decoded charge per cell is bounded by $C\langle D\rangle/J$.

## Full thermodynamic pressure and entropy

All densities here are **per $b$ physical sites**. Take the thermodynamic
limit first at each fixed $t,T$. Let $f(T)$ and $e=f(0)$ refer to the full
physical system. Write $f_0(\theta)$ for the free-code density in band
units. The fixed twists and number parity do not affect this density.
At any positive fixed $\theta$ the free products in the two parities
differ from half their unconstrained products by a relative error bounded
by a product of $|\tanh(e_a(k)/(2\theta))|$ tending to zero. The two
grids have the same Riemann integral.

By (4) of ENERGY the code density minus $e_\infty+v_\infty$ is
sandwiched by the two values

$$
  (1\pm\alpha)\big[f_0(\theta/(1\pm\alpha))-e_\infty\big]
                \ \pm C\epsilon^2/\alpha .
$$

For $0<\theta<\theta_0$ the bracketed expressions after scaling differ
from $f_0(\theta)-e_\infty$ by at most $C\alpha\theta^2$.
Indeed the derivative in the scaling factor is the free excitation
energy density, bounded by $C\theta^2$ by mode counting. Choose
$\alpha=\min(1/2,\epsilon/\theta)$ and combine (2), (3) and
[the full-wall pressure bound](../d8_gibbs_walls_20261218/README.md).
For constants $c_0,C>0$ this gives

$$
 \left| \frac{e-f(T)}{\tau}-(e_\infty-f_0(\theta))\right|
 \le C\big[\epsilon^2+\epsilon\theta+
                  \theta e^{-c_0\lambda^2/T}\big].             \tag{5}
$$

The scale in the last exponential is set by changing wall pattern.
For the pressure $-f_0$ the integral after subtracting the sea is
$\theta \int \sum_a\log(1+e^{-|e_a(k)|/\theta})\,dk/(2\pi)$.
At each crossing change variables to the signed energy. The odd term
in the inverse-speed expansion integrates to zero. The two sides give
$2\int_0^\infty \log(1+e^{-x})\,dx=\pi^2/6$. Hence for
$A=(\pi/12)\sum_a |v_a|^{-1}$, summing over the **crossings**,

$$
 e_\infty-f_0(\theta)= A\theta^2+O(\theta^4).
$$

It follows that at $t^{14}\ll T\ll t^{12}$ the full-chain free-energy
drop is $(A+o(1))T^2/\tau$. Entropy per cell is
$(2A+o(1))T/\tau$. To justify differentiation, use convexity of
$e-f$ and sandwich each one-sided derivative by the secants at
$(1-h)T,T,(1+h)T$ for fixed $0<h<1$. After division by $T/\tau$
their limits are $(2\mp h)A$. Now send $h$ to zero.
This handles the full interacting chain without interchanging a
small-$t$ limit and a derivative.

## Low spectrum and torus on growing rings

Fix $a>0$ and take $J\to\infty$, $t\downarrow0$, $J\epsilon\to0$.
Measure energy by $J/\tau$ relative to $J e_{\rm ref}$, i.e.
$X=(J/\tau)(H_{\rm phys}-Je_{\rm ref})$. Use
$X_0=J(H-J e_\infty)$ on the spin code. Then

$$
  \operatorname{Tr}e^{-aX}
      = b\operatorname{Tr}e^{-a X_0} +o(1).                    \tag{6}
$$

For the code use (4) of ENERGY with $\alpha=J\epsilon$. The scaled
operator $J(H_c-J(e_\infty+v_\infty))$ lies between
$(1\pm\alpha)X_0\pm O(J\epsilon)$ by (1) there. The free traces
are bounded above, bounded away from zero and equicontinuous for $a$
on compact positive intervals. Indeed $X_0$ is a bounded shift of
$J(H-E_J)$ in either twist. The number of one-particle excitation
energies in scaled $[0,R]$ is at most $C(1+R)$ by counting.
Thus $\prod_{a,k}(1+e^{-cJ|e_a(k)|})$ is uniformly bounded for every
$c>0$, also controlling the derivative on smaller compact intervals.
A parity-corrected sea costs bounded scaled energy. This proves the
trace comparison on the code by the variational ordering of eigenvalues.
In (2) the error in the log trace is at most
$Ca J^2\epsilon^2+J\log(1+8^b e^{-a c'J\lambda/\tau})=o(1)$.
Equation (1) of the Gibbs proof at $T=\tau/(aJ)$ adds the factor $b$
with an $o(1)$ error. This proves (6). Using the true thermodynamic
energy $e$ instead of $e_{\rm ref}$ is allowed by (3) in infinite volume.

More precisely, list eigenvalues with multiplicity. Every bounded
scaled low level agrees to $o(1)$ with the correspondingly ordered
level of $b$ copies of $X_0$. In the selected sector the upper bound
uses code compression in (1) and min–max. The lower comparison there
has every nonempty defect block at least $c'\lambda$ above the code
minimum before the common $CJ\tau\epsilon^2$ error, by the missing-term
estimate in (2). The ground wall comparison separates other sectors
by at least a constant times $\lambda^2$ in physical units. Both
separations diverge on the scale $J/\tau$. Apply the two code
inequalities above to the ordered eigenvalues. The same argument
from the lower side precludes extra bounded levels.

The free grid offsets are retained in (6). They generally depend on
$J$. Neither the finite-aspect-ratio formula nor (5) is a fixed-$t$
infrared theorem.
