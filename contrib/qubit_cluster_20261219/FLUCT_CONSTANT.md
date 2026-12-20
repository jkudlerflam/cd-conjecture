# Convergence of the matrix determinant remainder

**[Proved.]** Write $v=\operatorname{arctanh}(u)/\pi$ and
$c_v=1/2+2v^2$ for $0\le u<1$. For the
[count and oscillator symbol](FLUCT_DET.md), there exists
a function $K(u)$ such that
$$
 \mathcal E_L(G)-c_v\log L\longrightarrow K(u).
$$
Uniformly for $L\ge2$,
$$
 |\mathcal E_L(G)-c_v\log L|
     \le C\left(1+v^4+\frac{1+v}{\sqrt{1-u}}\right).             \tag{LE6}
$$
Thus the entire remainder has an integrable bound in $du$.
We work before the constant normalization to avoid paying
the condition number of $G_\infty$.

## Setting up the cell path

Use the [interval grouping](FLUCT_FISHER.md#grouping-the-interval),
$N=\lfloor L\rfloor$, $b=L/N$. Use the **unnormalized**
cell symbol with blocks $G((2\pi j+\theta)/b)$ in the modes
$e^{i(2\pi j+\theta)x}$, and $C=I\otimes G_\infty$ in
[(LE1)](FLUCT_EDGES.md). Thus (LE1) equals
$\mathcal E_L(G)$. Write
$$
      M(f)=\begin{pmatrix}1&u e^{if}\\u e^{-if}&1\end{pmatrix},
      \qquad f(q)=\tfrac{\pi}{2}\operatorname{sgn}q-\arctan q .
$$
Then $G(q)=s(q)M(f(q))$ and $G_\infty=M(0)$. Below all
paths have a fixed number of steps of parameter length one,
operator norm bounded by a numerical constant and lower
bound $c(1-u)|2\sin(\theta/2)|I$ with numerical $c>0$.
We check (LE2) with bound $O(1+v)$ and convergence (LE4)
as $b\to1$ for fixed $u$. Each change in (LE1) thus has a
finite limit and costs at most $C'(1+v)/\sqrt{1-u}$.
For fixed $u$ the logs are integrable throughout. Near
zero just two coordinates vanish linearly and the remaining
blocks have bounded inverse and bounded Hilbert-Schmidt
difference from their reference. The same conclusions for
the normalized symbols follow by the fixed positive constant
congruence, or by integrating the bounded path derivatives.

### 1. Removing the phase at high frequencies

Take a smooth even cutoff $\chi_0(q)$ equal to one on
$|q|\le\pi/16$, zero on $|q|\ge\pi/8$, with values in $[0,1]$.
Change $f$ linearly to $f_0=(\pi/2)\chi_0\operatorname{sgn}$.
This is unitary conjugation with generator for
$\dot\Psi=\Psi J+J^*\Psi$ given in each frequency mode by
$\operatorname{diag}(-i(f_0-f),0)$. The difference is smooth
across zero. At high frequency it is $-1/q+O(q^{-3})$,
with differentiated expansions.

Here is the trace-norm check, since the generator itself
need only be Hilbert-Schmidt. In the fixed Fourier basis
before conjugation by multiplication by $e^{i\theta x}$,
the scalar difference is a constant multiple of
$D=\operatorname{diag}_{j\ne0}(1/j)$, extended by zero
at zero, plus a smooth trace-class family. The multiple
is $-b/(2\pi)$ and the remainder and all its derivatives
are $O((1+|j|)^{-2})$ on the diagonal. The commutator
$[x,D]$ is trace class. Off the diagonal for $j,k\ne0$
its entries are a constant times $(-1)^{j-k}/(jk)$ by
integrating the Fourier coefficient of $x$. This is a
rank-one matrix with a summable diagonal removed, and the
zero row and column are finite-rank additions. Thus all
positive-order derivatives after conjugation are trace
class with uniform bounds. They match at the endpoints
by mode reindexing. In particular three integrations by
parts give (LE2). The same check for differences as $b\to1$
gives convergence in (LE2). For (LE4) the mode bases are
the same and the scalar factors converge in ratio uniformly.
The phases converge uniformly as well, which suffices
for each fixed $u<1$.

### 2. Separating the constant mode

Use the smooth localized rotation of
[the constant mode](FLUCT_FISHER.md#reduction-at-zero-frequency)
equal to the specified rotation for $|\theta|\le\pi/3$
and cut off before $\pm\pi$. Its generator and derivatives
have uniformly bounded trace norm, so (LE2) holds. This
conjugation is independent of $b$. The only nonzero phase
is now on the constant mode, on $|\theta|\le\pi/4$ since
$b\le2$.

Call the rotated scalar cell multiplier of $s$ alone $S_b$.
Near zero it splits into the constant coordinate $s(\theta/b)$
and the uniformly invertible other modes. Elsewhere it is
uniformly invertible away from zero. The difference $S_b-I$
is smooth of trace class off zero with uniform bounds away
from zero, since $s(q)-1=O(q^{-2})$ at infinity with
differentiated expansions. The other-mode block has the
same smoothness through zero.

### 3. Replacing the scalar size

Write $P_0$ for the scalar constant-mode projection and
$s_*=|2\sin(\theta/2)|/b$. Move $S_b$ along a straight
segment $S_t$ to $I+(s_*-1)P_0$. Tensor with $G_\infty$
except that on the constant mode wherever $f_0$ is active
use $M(f_0(\theta/b))$. On this region the scalar symbol
splits at $P_0$ throughout. Thus a generator for the full
path is
$$
               J=\tfrac12 S_t^{-1}\dot S_t\otimes I_2 .
$$
The apparent singularity is removable because the ratio
of the two constant-mode sizes near zero is the smooth
positive function
$$
       \frac{2\sin(\theta/2)}{\theta}
                     \sqrt{1+(\theta/b)^2}.
$$
Consequently this is a smooth periodic trace-class generator
with uniform derivative bounds. Its derivatives through order
three converge in trace norm as $b\to1$ by the same mode
estimates and the displayed ratio. For the relative symbol
bounds use the splitting near zero and ordinary norm
continuity on the uniformly invertible portion at fixed $u$.

### 4. A pair of scalar symbols

Only the constant mode still varies with frequency. On it
write $H(f)=\left(\begin{smallmatrix}0&e^{if}\\e^{-if}&0\end{smallmatrix}\right)$,
$t_u=\sqrt{1-u^2}$. Then $M(f)=t_u\exp(\pi vH(f))$.
Choose a smooth even cutoff $\chi$ in $[0,1]$, one near
zero and supported in $|\theta|<\pi/16$. Replace the
exponent by $\pi v\chi H(f_0)$ by linear interpolation,
where $f_0$ is evaluated at $\theta/b$. The generator
$\pi v(\chi-1)H(f_0)/2$ is smooth through zero and
periodic. Its first three derivatives cost $O(v)$ and
converge as $b\to1$. The eigenvalues before multiplying
by $s_*$ stay between $1-u$ and $1+u$.

On the support of $\chi$, $H(f_0)=\operatorname{sgn}(\theta)H(\pi/2)$
almost everywhere. In a fixed eigenbasis of $H(\pi/2)$ the two
exponents now read $\pm\pi v\chi\operatorname{sgn}\theta$.
Move them linearly to $\pm v(\pi\operatorname{sgn}\theta-\theta)$.
The differences are smooth periodic functions, including at
zero. Half the differences give the generators. The same
eigenvalue bounds apply. In both steps (LE4) follows by
uniform continuity away from zero and the common scalar
ratio near zero.

The complementary modes agree with their reference throughout
these last steps. On the two-dimensional block the regularizing
traces cancel exactly, as do constant congruences and scalar
multipliers in the bulk subtraction. The resulting determinant
is the product for $\phi_v,\phi_{-v}$ of
[(LIH5)](FLUCT_FISHER.md#the-pure-scalar-formula-at-this-exponent).

### 5. Uniform control of the scalar remainder

Set $d=1/4+v^2$ and
$$
 b_j=\log\frac{\Gamma(j)\Gamma(j+1)}
                   {|\Gamma(j+1/2+iv)|^2}.
$$
Stirling at fixed $v$ gives $b_j\to0$. The gamma recurrence
gives $b_j-b_{j+1}=\log(1+d/(j(j+1)))$. Consequently
$$
 0\le d/j-b_j\le\tfrac12 d^2\sum_{k\ge j}\frac1{k^2(k+1)^2}
                 \le C d^2/j^3 .
$$
Thus $2\sum_{j=1}^N b_j-2d\log N$ converges and is bounded
by $C(d+d^2)$. Since $\log L-\log N=\log b\to0$, adding the
converging changes along the path proves (LE6) and the
claimed limit.

Codex GPT-6, 2026-12-20. Analytic proof. No independent review.
