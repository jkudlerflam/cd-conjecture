# Compressing the simultaneous schedule

**[Proved, fixed ring.]** In [bond (8)](ALTERNATING.md)
one can replace $(U,T_0,N,H)=(M^{92},M^{43},M^{20},M^7)$ by
$$
      (U,T_0,N,H)=(M^{10},M^7,M^{11/2},M^{7/2}).
$$
In particular the largest to unit-hop entry ratio drops to
$M^{10}$ at the same leading data scale $M^{-2}$. The
smallest beta entry is $S t^4 M^{-2}$, so a large ratio
remains. The estimates below fix $t,L$ and compare ordered
eigenvalues at real thresholds $E=O(M^{-2})$.

Let $p_i$ denote the four displayed scales, $D_i$ their
positive penalty operators and $V_i$ the forward terms with
their square roots removed. In particular $V_2=0$, and
$\|V_1\|,\|V_3\|=O(\sqrt M)$, $\|V_4\|=O(1)$. Write
$$
 {\cal H}-E=\sum_i[p_iD_i+\sqrt{p_i}(V_i+V_i^\dagger)]+K_b,
                 \qquad \|K_b\|=O(M).
$$
Use $\Pi_i$ for the joint kernel through $i$, $\Pi_0=I$,
$E_i=\Pi_{i-1}-\Pi_i$ and $R_0=\Pi_4$ for regular words.
Let $P_0$ be the neutral subspace of [the source proof](SOURCE.md).
We show that the exact Schur operator on $R_0$ differs from
the sequential result including spectral subtraction by a
matrix $\mathcal E$ with
$$
 \|\mathcal E\|=O(M^{-1/4}),\quad
 \|\mathcal E P_0\|=O(M^{-5/4}),\quad
 \|P_0\mathcal E P_0\|=O(M^{-7/2}).                             \tag{9}
$$

## All regular inputs

On the eliminated space use the congruence
$W_b=\sum_i p_i^{-1/2}E_i$. Write
$G_0=\bigoplus_i E_i D_i E_i$ on these blocks. It is
positive definite independently of $M$ at fixed length.
In
$$
       G=W_b({\cal H}-E)W_b
$$
the penalty contribution on diagonal $i$ differs from
$G_0$ by $O(p_{i+1}/p_i)$ (zero on the last block).
For $i<j$ the $(i,j)$ penalty block is
$O(\sqrt{p_j/p_i})$. Indeed only penalties numbered
at least $j$ act there. Furthermore $\Pi_i V_i=0$,
so $\|W_b\sqrt{p_i}V_i\|\le\|V_i\|$. Hence the entire
nonpenalty part of $G$ is $O(\sqrt{M/H}+M/H)=O(M^{-5/4})$.
In particular $G^{-1}$ stays bounded and the high block
is positive.

The scaled off-block $F_b=W_b({\cal H}-E)R_0$ has leading
part $F_0=\sum_i E_i V_i R_0$ of norm $O(\sqrt M)$.
The sequential return is $-F_0^\dagger G_0^{-1}F_0$.
The $K_b$ part of $F_b$ is $O(M/\sqrt H)=O(M^{-3/4})$.
The terms landing in earlier blocks are
$O(\sqrt{MN/T_0}+\sqrt{H/N})=O(M^{-1/4})$ on block two
and $O(\sqrt{MN/U}+\sqrt{H/N})=O(M^{-1})$ elsewhere.
The reverse emissions vanish on regular inputs.

Now $G-G_0=O(M^{-3/4})$, so the quadratic and higher
inverse corrections in the return cost $O(M^{-1/2})$.
In the linear inverse correction against $F_0$, omit block
two since $E_2 F_0=0$. The remaining penalty blocks are
$O(M^{-1})$, with the largest order only between 3 and 4
where $\|E_4 F_0\|=O(1)$. On the other blocks they are
$O(M^{-3/2})$ or smaller. Together with the nonpenalty
bound this gives $O(M^{-1/4})$ in the return. Crosses
of $F_b-F_0$ with $F_0$ against $G_0^{-1}$ see no block
two either. Their cost is at most $O(M^{-1/4})$, and
all remaining products are smaller. This proves the
first bound in (9).

## Neutral columns

On neutral inputs the first and fourth emissions vanish.
The third has just two types. Write $V_3 P_0=C+D$ with
$C$ the emissions to BA and $D$ the $WW\to AA$
emissions. The complete list for $C$ is
$$
\begin{array}{c|c|c}
 \text{input pair}&\text{output block}&\text{coefficient}\\\hline
 AW & BAWB & 2\sqrt M\\
 0A & BAWWB & \sqrt t\\
 B1 & AWWBA & \sqrt t
\end{array}
$$
The last two rows occur at wrong guard bits. The two-bit
separation ensures a bit still bounds the new block.
Both $C,D$ have norm $O(\sqrt M)$. The $D$ images
are $AAAB$ and hence lie in $E_1$. The $C$ images
are the three blocks above, untouched by either switch
and carrying exactly one CC. Thus their penalty is
exactly $N$, and $V_1,V_1^\dagger,V_4,V_4^\dagger$
annihilate them. Moreover $V_3^\dagger C$ is the full
translated $v$ counterterm on $P_0$. Only the same BA
can be erased and no AA occurs in these images. Every
image of $V_3 C$ contains a CC. Finally $C^\dagger K_b P_0=0$.
The only possible off-diagonal terms on these inputs
are the $j$ changes, walks, data moves and replacements
within the $v$ row. For these replacements the flanks are
a bit and W in either order. None creates BA.

Use trial high component $X=-C/\sqrt N$ on $P_0$.
Its scaled high residual is
$$
 \mathcal R=W_b({\cal H}-E)(P_0+X)
   =W_b[\sqrt N D - V_3 C - K_b C/\sqrt N]
   =O(\sqrt{MN/U}+M/\sqrt N+M^{3/2}/\sqrt{NH})
   =O(M^{-7/4}).
$$
Here the other terms in $K_b P_0$ after the $v$ cancellation
are regular. For $V_3 C$ all images with a CC are orthogonal
to $\Pi_3$, hence $W_b$ costs at most $1/\sqrt N$.
The trial regular column is the sequential column plus
$R_0 K_b X=O(M^{3/2}/\sqrt N)$. Correcting it to the exact
Schur column costs $\|F_b^\dagger G^{-1}\mathcal R\|
=O(M^{-5/4})$.

With trial components on both sides, the compressed form
on $P_0$ differs from the sequential one just by
$C^\dagger K_b C/N=O(M^{-7/2})$. Indeed $C^\dagger D=0$
and $C^\dagger V_3 C=0$ since no $V_3$ move between
single-BA images is possible. Creating a new AA cannot
give BA alone. Creating BA at another intact marker gives
two pairs, and replacing an adjacent $0B$ on the left
of the existing A gives BAA. Replacing AW at the existing A gives BBA as a
substring, as does replacing $A1$ there. These exhaust
moves touching the BA. Completing the square subtracts
$\mathcal R^\dagger G^{-1}\mathcal R=O(M^{-7/2})$.
This proves (9).

## Passing to the data scale

In the regular space eliminate $Q=R_0-P$ as in the
[source proof](SOURCE.md). Its inverse has norm $O(M^{-1})$
and changes by $O(M^{-9/4})$. Original couplings from
$P_0$ are bounded and from $P-P_0$ are $O(\sqrt M)$.
Using (9) on both endpoints and the inverse shows that
the resulting errors on the $(P_0,P_0)$, mixed and
$(P-P_0,P-P_0)$ blocks are respectively
$$
            O(M^{-9/4}),\qquad O(M^{-5/4}),\qquad O(M^{-1/4}).
$$
The unperturbed mixed entry at this step is $O(M^{-1})$
because $P L_1 B A P_0=0$. The next gap is order one,
so eliminating $P-P_0$ preserves the $O(M^{-9/4})$
bound on $P_0$. This is below the energy resolution
$M^{-2}$ even before the wrong-bit test. Comparison
at real thresholds gives the same limiting data operator
as the sequential proof, with scaled error $O(M^{-1/4})$.
All estimates retain finite-length constants.

Correction, 2026-12-19. An earlier version omitted the
$0A,B1$ rows of $C$. Including both preserves the inverse,
counterterm and residual estimates above. Run `python3 neutral.py`
with NumPy from this directory, under a second. The
[check](neutral.py) covers all guard bits and two complete
markers with equal bit gaps two through four and verifies
the switch component of AAAB. See [output](neutral.txt).

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
The [uniform power proof](UNIFORM_POWERS.md) gives smaller
exponents and a thermodynamic comparison using more local
information about the charged blocks.
