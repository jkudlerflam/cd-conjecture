# Normalization and local contacts after changing one material rank

**[Proved.]** Let $\mathcal U$ be the [anchored map](CUT.md)
on charge coordinates, with either sign, acting on
vectors as in [(11)](WINDOW.md). Fix $D$ before
taking $L\to\infty$ and then $s\downarrow0$. For any
fixed integer $r$ and arbitrary incoming internal
contraction $B$,
$$
 \begin{split}
       \langle\Psi,\mathcal U^*\mathcal U B\Psi\rangle
                                   &=\langle B\rangle+o_D(1),\\
       \langle\Psi,\mathcal U^* A'_{j+r}\mathcal U B\Psi\rangle
                             &=\alpha\langle B\rangle+o_{D,r}(1),
       \qquad \alpha=1/2-2/\pi^2 .                            \tag{18}
 \end{split}
$$
Here $A'$ is an outgoing contact. If an internal
isometry is used, each tested output matrix is
pulled back by that isometry before applying (18).
In particular these are uniform statements about
the internal density matrices. They do not require
the material state to factor from the incoming charge.

## A cylinder seen from the anchor

Let $O$ be a bounded diagonal test in a fixed physical
window relative to the output position of $j$. On
the output rows where that position equals $z$, the
test is $O_z$. Its limiting expectation with $B$
under (12) is
$$
                       2\omega(n_0 O)\langle B\rangle+o_D(1)   \tag{19}
$$
where $\omega$ is the half-filled free charge sea.
To prove this, split each output pair into its two
positions $z=x-D$ and $z=x-D+1$. The row projector
for either position is $n_z P'_j(z)$, counting after
site $z$. There are no cross terms since the test
is diagonal. First replace the relative map at $x$
by its truncation to a fixed large radius $b$.
The rank-summed error in each vector is at most
$C/b$ by the degree sums in (12), uniformly also
on $B\Psi$ since the charge count moments are
unchanged or reduced by an internal contraction.

For this fixed local map $K_{x,b}$, split into
components by change $d$ of the count up through
$z$. There are finitely many, obtained by Fourier
resolution of that count. Write the components
as $K_d$ in this paragraph. Then
$$
 K_{x,b}^* n_z O_z P'_j(z) K_{x,b}
       =\sum_{d,e} P_{j-d}(z) K_d^* n_z O_z K_e .
$$
Indeed the left component fixes the required **bra**
rank, and the test does not change the count. Each
remaining neutral product acts on a finite incoming
window in the ordinary charge chart. Its matrix
coefficients are independent of the exterior
occupations. The two ordered insertions or deletions
cancel outside the window and their CAR signs are
those of the ordered matrix elements in (9).

For each of the two choices of $z$ the origin average
and the sum on admissible even $x$ give a factor
tending to $1/2$ times the sum over all physical cuts.
For fixed enumerated $x$ the origins place $z$ at
every site exactly once. Use the cut identity (1)
of [RATES](../vacancy_rate_20261218/RATES.md), valid
on (11), for every $d,e$. Each rank gives the same
factor $2\langle B\rangle$ multiplying the free
expectation. Summing the components restores the
unrestricted local expression
$\omega(K_{x,b}^* n_z O_z K_{x,b})$, in relative
coordinates. Then let $b\to\infty$.

On a free input sea the full insertion gives exactly
the free output sea. Indeed second quantization
applies $V_x$ to the occupied space and adds
$\eta_{-,x}$, giving the same projection by the
[one-body identity](README.md). Equivalently expand
the fields of a local word into the image and the
two missing lines, using the intertwining identities
of (9) and Wick contraction. For deletion the
projection $J_x J_x^*$ prescribes the missing
negative line filled and the positive line empty,
and has expectation one in the free sea. The
remaining occupied space pulled back by $V_x^*$
is again $\Pi$. Thus the limit for either sign is
$\omega(n_0 O)$, independently of which position
was chosen. This proves (19).

## Passing to contacts

Taking $O=1$ gives normalization. Under the free
law conditioned on $n_0=1$ there are infinitely many
particles on both sides almost surely. For example
a length $b$ count has mean $b/2$ and variance
at most $b$ by Wick's rule before conditioning.
The conditional probability of any exceptional
event is at most twice the original one.
Consequently a test of the adjacency at label
offset $r$ is a cylinder up to a vanishing error
as its window increases. The failure to find the
needed particles is itself a cylinder event, so
(19) with $B=I$ controls this error on the actual
output too. For general $B$ use the same bound
since $B$ commutes with charge and is contractive.

The free law seen from an occupied site is invariant
under moving to the next occupied site. Partition by
the positive distance to that site and translate
each event backwards by the distance. The resulting
events partition by the distance to the predecessor.
Thus every label offset has the same free contact
mean $2\omega(n_0 n_1)=1/2-2/\pi^2$, proving (18).
The first statement of (18) with $B=I$ also holds
between different incoming vectors by polarization.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
