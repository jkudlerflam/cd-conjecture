# Exact hopping from one linear system

**[Proved, independently checked]** Let the two real charged paths have identical hopping $w>0$, length $n+1$, and mass $a>2w\cos[\pi/(n+2)]$. Use the physical endpoint $(n,0)$ and equal-magnitude balanced ports. For rational $a,w$, every entry of the leading intercell transfer is rational and can be obtained with $O(n^3)$ arithmetic operations. The bound counts operations on exact numbers. The integer bit lengths depend on the inputs.

The full positive Gram $G$ in the [physical derivation](transfer/README.md) has entries $G_{pq}=\int_0^\infty f_p(t)f_q(t)\,dt$, $0\le p,q\le n$. With $C=aI-w A_{n+1}$ and $K(t)=e^{-tC}$, the functions are $f_p=K_{0p}*K_{p0}$. The physical hopping is $T_{ij}=-G_{n-i,j}$ on $0\le i,j<n$. The Gram also follows directly by differentiating the endpoint resolvent against separate left and right diagonal potentials. The two insertion orders are equal by reality. Each derivative of a one-coordinate heat kernel gives one factor $-f_p$.

Put $Q_j(s)=\det(sI+C_j)$ for a path with $j$ vertices, $Q_0=1$, $Q_1=s+a$. Endpoint expansion gives $Q_{j+1}=(s+a)Q_j-w^2Q_{j-1}$. The cofactor of a path endpoint resolvent gives the Laplace transforms

$$
\widehat f_p(s)=\frac{b_p(s)}{q(s)},\qquad b_p(s)=w^{2p} Q_{n-p}(s)^2,\qquad q(s)=Q_{n+1}(s)^2.
$$

Write $D=2(n+1)$ and $q(s)=\sum_{j=0}^{D} q_js^j$, $q_D=1$. Let $B$ be the upper-shift companion with entries $B_{i,i+1}=1$ for $i<D-1$ and last row $(-q_0,\ldots,-q_{D-1})$. Put $e=e_{D-1}$. Direct substitution gives $(sI-B)^{-1}e=(1,s,\ldots,s^{D-1})^t/q(s)$. In ascending-power coefficient vectors with zero padding, $f_p(t)=b_p^t e^{tB}e$ and

$$
G_{pq}=b_p^t P b_q,\qquad
P=\int_0^\infty e^{tB}ee^t e^{tB^t}\,dt,\qquad BP+PB^t=-ee^t .
$$

All zeros of $q$ have negative real part. This also proves uniqueness of the Lyapunov solution by differentiating $e^{tB}P e^{tB^t}$ for the homogeneous equation. Its upper-left equations give $P_{i+1,j}=-P_{i,j+1}$. Thus $P_{ij}=(-1)^i m_{i+j}$ and symmetry makes all odd $m$ zero. Extend the last odd moment $m_{2D-1}$ by zero. The last-column equations reduce to one $D$ by $D$ system

$$
\sum_{k=0}^{D-1} q_{2k-i} m_{2k}
 = \frac{(-1)^{D-1}}{2}\,\mathbf{1}_{i=D-1},\qquad 0\le i<D ,
$$

with out-of-range coefficients zero. Conversely these equations and the antidiagonal rule reconstruct the whole Lyapunov solution. A homogeneous solution would yield a zero homogeneous Lyapunov matrix, so the reduced system is nonsingular. The implementation generates the continuants, solves the reduced equations by fraction-free elimination, and performs the two dense matrix products. [Standard-library evaluator](path_transfer.py)

The independent auditor built the full square grid with its original source and verified equality of every full-Gram entry at $n=1,\ldots,5$ for $a=2,8$, $w=1$. A further test used $n=4,a=3,w=7/5$. The archived $n=2,3$ transfer matrices and every Fourier coefficient of Team A's four-flavour mass-2 determinant also agree exactly. [Independent code](audit/check.py) · [Output](audit/checks.json)
