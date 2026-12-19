# A direct bond cannot add a neutral species to the read table

**[Proved, quantitative local restriction.]** Suppose an
XY boundary in the [four-state domain encoding](README.md)
has three orthonormal internal states on its two sites.
Try to retain the exact two-state reading step, plus a
third neutral state which neither emits nor absorbs a
reading state during this step. Even if its own motion
is arbitrary, every direct nearest-neighbour implementation
misses the target by at least
$\sqrt{w^2+g^2}/2$ in Frobenius norm on the six input and
six output channels. If the neutral state stays still
the bound doubles. This applies to all complex boundary
bases, including singular limits of a varying encoding.
It does not cover returns through high states, or a
different rule for storing the bits.

## The one-step span

Let the internal states be
$|s\rangle=\sum_{b,y}E_{bys}|X_bY_y\rangle$,
$s=0,1,2$, with $E^\dagger E=I_3$ after joining the
first two indices. Consider an interior right shift
$$
          |s\rangle Y_c\ \longrightarrow\ X_b|q\rangle
$$
with all exterior bits free. Rearrange the amplitudes as
a matrix $M_{bs,qc}$. This preserves Frobenius distance.
Only the two bonds incident to the changed central
group can contribute. The left bond may map the old
boundary to XX and the right bond may map YY to the
new boundary. Thus for some arrays $A,B$,
$$
 M_{bs,qc}=\sum_x A_{bxs}\overline{E_{xcq}}
                      +\sum_y E_{bys} B_{qyc}.
$$
Define $L_{bs,y}=E_{bys}$ and $R_{qc,x}=E_{xcq}$.
Write $P,Q$ for projections onto their respective column
spaces. It follows that $(I-P)M(I-Q)=0$ and
$\operatorname{rank}M\le4$. This test includes arbitrary
one-site terms allocated to the bonds.

In the rearranged order grouping $s,q=0,1$ first,
the target is $T=T_0\oplus N$ where $N$ is any two by
two neutral step. For rows ordered by $(b,s)$ and columns
by $(q,c)$ the read block is
$$
 T_0=\begin{pmatrix}
 -w&0&0&g\\
 0&g&-w&0\\
 0&w&g&0\\
 -g&0&0&-w
 \end{pmatrix}.
$$
Thus $T_0$ is $\kappa=\sqrt{w^2+g^2}$ times an orthogonal
matrix for **every** real $w,g$ with $\kappa>0$. This
makes the obstruction independent of the hop ratio.

## An error even at zero neutral hopping

Let $F_L,F_R$ project onto the neutral rows and columns.
Both $\operatorname{tr}(P F_L)$ and
$\operatorname{tr}(Q F_R)$ are at least $1/2$.
Indeed $L^\dagger L\le 2I$, by tracing the three-state
projection $EE^\dagger\le I_4$ over its first spin and
transposing if needed. Thus $P\ge LL^\dagger/2$, and
$\|F_L L\|_F^2=1$ by normalization of the neutral state.
The right inequality follows by tracing the other spin.

Write $T_* =T_0\oplus 0$. The two projection inequalities
and the ranks of $P,Q$ give
$$
\begin{aligned}
 \|(I-P)T_*(I-Q)\|_F^2
 &\ge\|T_*\|_F^2-\|P T_*\|_F^2-\|T_* Q\|_F^2\\
 &\ge \kappa^2(4-3/2-3/2)=\kappa^2.
\end{aligned}
$$
Therefore $\|T-M\|_F\ge\kappa-\|N\|_F$. Also the rank
bound gives $\|T-M\|_F\ge\min(\kappa,\|N\|_F)$.
Indeed on a two-dimensional subspace of the kernel of
$M$ the squared error is at least the sum of the two
smallest squared singular values of $T$. Those values
come from four copies of $\kappa$ and the two singular
values of $N$. Combining the bounds proves the claim.
At least one physical input column has error at least
$\kappa/(2\sqrt6)$ in Euclidean norm.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 neutral.py` here with NumPy, about a second.
The [script](neutral.py) tests the factorization and
bounds at $w=3,g=2$ on 2,500 complex orthonormal frames
and five neutral norms with random orientations. Seed 19.
[Output](neutral.txt). The inequalities use no sampling.
