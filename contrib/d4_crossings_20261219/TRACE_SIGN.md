# Sign tests for common velocity

**[Proved.]** Use the [nearest-cell pencil](COMMON_DEGREE.md)
of size $2m$, $m\ge2$, with full simple crossings away from
multiples of $\pi/2$. Label the roots of $Q$ by
$0<x_1<\cdots<x_m<1$ and write
$D(x)=\sum_{j=0}^{m-1} d_j x^j$ for the adjugate trace
divided by $\sin k$. These statements apply to real
nearest-cell transfers independently of their microscopic
origin.

* Count adjacent sign changes of $D(x_i)$ by $s$. Equal
  absolute velocities require
  $s+\deg D\ge m-1$. In particular at least $m-1-\deg D$
  distinct gaps between roots of $Q$ must contain a zero of
  $D$. This refines the [degree bound](COMMON_DEGREE.md#how-many-coefficients-are-necessary).
* If the node signs are all the same, equality forces
  $d_0\ne0$ and **$d_{m-1}/d_0>1$**. Thus for instance the
  open region
  $$
           1+\sum_{j=1}^{m-1}\min(0,d_j/d_0)>0,\qquad
                     d_{m-1}/d_0<1
  $$
  excludes equal speeds without locating any individual
  roots. Here $d_0\ne0$ is understood. No bound on the
  positive intermediate coefficients is needed.

## Counting forced changes

Put $a_i=\sqrt{x_i}$, $\sigma_i=\operatorname{sign}(D(x_i)/Q'(x_i))$.
Under equality, the [residue formula](COMMON_DEGREE.md#test-without-the-individual-velocities)
gives $D/Q=c\sum_i\sigma_i a_i/(x-x_i)$ for $c>0$.
If $h=\deg D$, expansion at infinity kills the first
$m-1-h$ moments
$$
 \sum_i\sigma_i a_i^{2j+1}=(2j+1)\int_0^1 t^{2j}T(t)\,dt,
 \qquad T(t)=\sum_{a_i>t}\sigma_i,\quad j=0,\ldots,m-2-h .
$$
Thus $T$ needs at least $m-1-h$ sign changes, ignoring
zero intervals. Otherwise a polynomial in $t^2$ of smaller
degree than $m-1-h$ with a simple root between each two
successive opposite signs would have nonzero integral
against $T$.

From right to left this integer step function starts at
zero and moves by $\pm1$. Each sign reversal needs two
consecutive steps of the same sign, through zero. Distinct
reversals give distinct adjacent pairs. Since $Q'(x_i)$
alternates, these equal steps require opposite signs of
$D$ at the corresponding adjacent nodes. This proves the
first claim.

## When the signs agree

After removing a common sign take $\sigma_i=(-1)^{m-i}$
and put $P=\prod_i x_i$. Comparing at zero and infinity
gives
$$
 \frac{d_{m-1}}{d_0}
   =\frac{\sum_i\sigma_i a_i}
        {P(-1)^{m-1}\sum_i\sigma_i/a_i}.
$$
For odd $m\ge3$ the numerator is strictly larger than
$a_1$, and the alternating reciprocal sum is positive
and smaller than $1/a_1$. The ratio is greater than
$x_1/P>1$. For even $m$ pair consecutive nodes. The
numerator is the sum of positive differences
$a_{2j}-a_{2j-1}$ and the denominator divided by $P$
is the sum of the same differences divided by
$a_{2j}a_{2j-1}$. Hence the ratio is at least
$a_1 a_2/P>1$. In both cases the denominator is nonzero.

The constant one is sharp. Use the [two by two blocks](COMMON_DEGREE.md#sharpness)
with distinct radii increasing to one and alternating
signs, all speeds one. Their residue signs alternate, so
the trace has one sign at the nodes. The odd ratio tends
to one directly, and for the even ratio all the factors
$a_{2j}a_{2j-1}$ approach one.

## A quantitative check without evaluating individual speeds

For the same node sign hypothesis and nonzero $d_0$, put
$$
  b_i=(-1)^{m-i}\left(a_i-(-1)^{m-1}P\frac{d_{m-1}}{d_0 a_i}\right).
$$
For arbitrary absolute speeds $v_i>0$ the residues are
now proportional to $\sigma_i a_i/v_i$. Comparing the same
coefficients yields $\sum_i b_i/v_i=0$. If the sums of
positive and negative magnitudes are $b_+,b_->0$, then
$$
     \frac{\max_i v_i}{\min_i v_i}\ge
     \max(b_+/b_-,b_-/b_+).
$$
The bound uses only the roots and two trace coefficients.
It need not be attained when more coefficients are known.

Run `python3 trace_sign.py` here with NumPy and
[python-flint](requirements.txt), about one second.
The [ball check](trace_sign.py) places all three
[ordinary examples](README.md), [ten](TEN.md) and
[both](TWELVE.md) [twelve-bit](ONE_TWELVE.md) examples
strictly in the excluded region. The four-bit and six-bit
speed ratios are at least 1.513 and 2.256 respectively by
the two coefficients alone. At both ends of the [common
speed bracket](EQUAL.md) the ratio of coefficients exceeds
1.527, passing this necessary test. Existence within that
bracket uses the separate intermediate-value proof there.
[Output](trace_sign.txt). Codex GPT-6, 2026-12-19.
No independent review.
