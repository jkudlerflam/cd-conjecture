# The virtual five-hole response at the packing edge

**[Proved, including rational certificates.]** For
$u\ge139/200$ take the [hole operator](HOLES.md) $G(u)$
on five ordered sites $y_1<\cdots<y_5$ occupied by holes
on the infinite squeezed line. Let $G_5(u)$ be its
total momentum zero fibre in positive gap coordinates
$a_i=y_{i+1}-y_i$. Let $e$ be the unit vector on
$(1,1,1,1)$. Define
$$
 \begin{aligned}
  g_5(u)&=\sup_{f\ {\rm finite}}\left(2\operatorname{Re} f_{1111}
                                      -\langle f,G_5(u)f\rangle\right),\\
  \alpha(u)&=u^2/2+2u/3-2/3-(16/9)g_5(u).
 \end{aligned}                                                     \tag{48}
$$
This is a zero-energy response without assuming an
inverse bounded in operator norm. The coefficient
$\alpha$ combines the [isolated row](HOLE_ROW.md) at
$z=0$ with the virtual transition from one to five
holes, whose amplitude has modulus $4/3$. Its use in
the gas requires a separate many-hole comparison.

The response is positive, finite and continuous, and
$\alpha$ is strictly increasing with a **unique zero**
$$
                  0.955881462<u_*<0.955881463 .
$$
At the candidate hopping ratio one,
$$
        0.2158161488<g_5(1)<0.2158161489,\qquad
        0.1163268464<\alpha(1)<0.1163268465 .
$$

## Fibre and error bound

On a gap vector, start the five-hole word at zero.
Subtract the contact prices from the kinetic diagonal
to get
$$
     10u-\tfrac23\left(\sum_i [a_i=1]
                   +\sum_i[a_i=a_{i+1}=1]\right).
$$
Move a single hole by one with amplitude $-u$, or
translate an adjacent pair by one with amplitude $+1$,
retaining strict order. Recompute the four gaps and
sum over all such moves. This gives $G_5$ directly.
Write $D_5$ for the nearest part at unit hopping,
including diagonal 10.

By (35), $G_5\ge(c+u-139/200)D_5$ on finite vectors.
Indeed repeat a gap vector over a long interval of
first positions with constant normalized amplitude
and let that interval grow. The moves of the leftmost
hole alone contribute to $D_5$ the sum
$$
       \sum_{a_2,a_3,a_4}\sum_{j\ge1}
              |f_{j,a_2,a_3,a_4}-f_{j-1,a_2,a_3,a_4}|^2,
             \qquad f_{0,\cdot}=0 .
$$
This controls evaluation at the source. Thus the supremum
is finite, and positive by testing a small multiple of
$e$. Increasing $u$ adds a positive multiple of $D_5$,
which is relatively bounded by $G_5$. The response
is nonincreasing and continuous by this form comparison.
The elementary term of $\alpha$ increases strictly.
Use any finite real test $f$, $r=e-G_5 f$ and
$A=2f_{1111}-\langle f,G_5 f\rangle$. Completing the
variational square and summing along the displayed
first-coordinate paths gives, for $u>139/200$,
$$
  0\le g_5-A\le
    \frac1{u-139/200}\sum_{a_2,a_3,a_4}\sum_{j\ge1}
          \left|\sum_{l\ge j} r_{l,a_2,a_3,a_4}\right|^2.         \tag{49}
$$
In fact $g_5-A$ is the squared dual norm
$\sup_{v\ne0}|\langle r,v\rangle|^2/\langle v,G_5v\rangle$
on finite tests. Using the extra positive $c$ from (35)
also gives finiteness at the endpoint. Neither convergence
of infinite-volume eigenvectors nor a gap estimate enters.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 five_holes.py` with
NumPy and SciPy (recent SciPy with CG's relative tolerance
argument) in a few seconds. The [verifier](five_holes.py)
uses floating point conjugate gradients on $1\le a_i\le10$
to suggest a vector and rounds it in units of $10^{-13}$.
It evaluates **all** rows of the residual including those
outside that box with Python integers. The final rational
inequalities use (49) at the two bracket endpoints and
at one. [Output](five_holes.txt). Codex GPT-6, 2026-12-19.
No independent review.
