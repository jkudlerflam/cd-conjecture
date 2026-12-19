# Controlling every move that can change the phase estimate

Use the [tree, partitions and simultaneous cost](BLOCKS.md).
For a collection $\mathcal B$ of blocks at height $j$, define
$A_j(\mathcal B,v)$ by the same ordered absolute matrix sum as
in (1) of [the statement](README.md), keeping a move exactly
when the **output vector** changes in at least one of the blocks
in $\mathcal B$. Count the move only once. For $j=-1$ index
by leaves and keep all moves changing some indicator in their
union. At step $j$ denote by $\mathcal C$ all children of the
chosen blocks, using the same leaves at the first step.
In particular $|\mathcal C|\le 2|\mathcal B|$.

We prove
$$
         A_j(\mathcal B,v)\le K_j\big(E(v)+
                         e_j|\mathcal B|\|v\|^2\big),             \tag{1}
$$
with $K_j\le D r$, $e_j\le1$. Constants $D$ are polynomial
as in the block proof. Initially $K_{-1}=2(1+C)r$,
$e_{-1}=1$ suffices by the local matrix bound. The coefficient
of $E$ must stay bounded even as the number of levels increases.

## A localization step

For each of the chosen blocks set
$f=\sin\phi$, $h=\cos\phi$, with $\phi$ ramping linearly from
0 to $\pi/2$ as its input distance $D_w(z_I)$ goes from
$\theta_j/2$ to $3\theta_j/4$, clipped at the ends. Multiply
these two-way partitions to obtain joint weights $F_\alpha$.
The blocks where $f$ is used form $\mathcal B_\alpha$.
Let $\mathcal C_\alpha$ consist of their children, with the same
convention for leaves as above.

For an allowed move from $x$ to $y$, put
$\lambda_j=D(j+1)^4/(2^j r)^2$. The constant can be chosen
so that
$$
    0\le 1-\sum_\alpha F_\alpha(x)F_\alpha(y)\le\lambda_j .
$$
This follows from the preceding tensor product and Lipschitz
bounds. The difference vanishes unless some input changes,
so the move is counted by $A_{j-1}(\mathcal C,\cdot)$ whenever
it contributes. The partition identity then gives
$$
     \sum_\alpha E(F_\alpha v)\le E(v)+\lambda_j A_{j-1}(\mathcal C,v).
                                                                    \tag{2}
$$
By (4) of the block proof and the support of $f$,
$$
     \sum_\alpha |\mathcal B_\alpha|\|F_\alpha v\|^2
                    \le (4/c)\sum_\alpha E(F_\alpha v).           \tag{3}
$$

If a block's output actually changes, **both ends** of that move
have $f=1$ there. Indeed an input within $3\theta_j/4$ of a
phase would keep the other end within $\theta_j$ of the same
phase since $2bs/R_j<\theta_j/4$ at sufficiently large $r$.
This would give identical outputs. Consequently every move in
$A_j$ is counted on the children of a selected block in every
branch having nonzero product of the two endpoint weights.
The weights being nonnegative, summing the individual absolute
matrix elements proves
$$
 (1-\lambda_j) A_j(\mathcal B,v)
               \le\sum_\alpha A_{j-1}(\mathcal C_\alpha,F_\alpha v).
                                                                    \tag{4}
$$
The statement uses no bound on the number of branches.

## Closing the recursion

Apply (1) at the preceding height to the right side of (4),
then (3) and (2). With $K=K_{j-1}$ and $e=e_{j-1}$ the bound is
$$
 K(1+8e/c)\big((1+\lambda_j K)E(v)
                    +2\lambda_j K e|\mathcal B|\|v\|^2\big).
$$
It therefore suffices to set
$$
        K_j=K(1+8e/c)(1+\lambda_j K)/(1-\lambda_j),\qquad
        e_j=2\lambda_j K e .
$$
For explicit control choose $K_*=4 K_{-1}(1+8/c)$.
Since $K_*\sum_j\lambda_j\le D/r$, make this product at most
$\min(1,c)/1000$. While $K\le K_*$, all error factors decrease
by at least a factor two and
$\sum_{j\ge0}e_j\le 2K_*\sum_j\lambda_j$. The logarithm of the
accumulated factors after removing the initial $1+8/c$ is
bounded by
$$
          (8/c)\sum_{j\ge0}e_j+\sum_{j\ge0}(K_*+2)\lambda_j
                       <\log 2 .
$$
Using partial sums proves by induction $K_j\le K_*$ for all
heights. In particular, for the root output $z_*$ on the ring,
$$
 \sum_{x,y}|G_{xy}v_xv_y|1_{\{z_*(x)\ne z_*(y)\}}
                           \le K_*(E(v)+\|v\|^2).                \tag{5}
$$
The full indicator count in a low state can fluctuate extensively.
Equation (5) concerns only the transitions visible in the rounded
estimate. The length independence of (5) is what permits a ramp
of width proportional to $1/L$.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
