# All square-root sources in the pure-wall hierarchy

**[Proved.]** Take the four-state nearest-neighbour
[model (8)](VIRTUAL.md), including its invertible
normalized wall $\Omega$ and wrong head $Q$. Replace
$W+W^\dagger$ by **any** fixed Hermitian bond $D$.
Assume its sum has scalar compression to the full
regular space at every sufficiently large length.
This is the condition that the square-root order itself
leaves all regular states degenerate. Keep arbitrary
bounded bond counterterms and take $U$ then $V$ to
infinity at fixed ring size. Use the same interior
shift with two external spectators. To avoid a clash
of symbols call the full step $D_{\rm step}$ here.

With the notation of (10)–(11) there,
$$
 \begin{aligned}
   \sigma_2(\mathcal R(M))&\le 500\ell,\\
   \|M-T\|_F+500\ell&\ge
     \max\{\min(\kappa,\sigma_{\min}(T_N)),
                             \kappa\sigma_{\min}(N)/\sqrt2\}.
                                                               \tag{15}
 \end{aligned}
$$
In fact $\ell=0$ implies $\mathcal R(M)=0$ at every
fixed choice. No lower bound on the high test gaps
enters (15). The constant is loose. This rules out an
approximation through this whole source space to a
decoupled neutral unitary step and the original active
read. The assumption of a scalar intermediate order
matters. A further selection at that order, a simultaneous
limit of the two high scales or different wall spaces
are separate problems.

## Reduction of the bond

After the first limit discard all matrix elements into
or out of the forbidden YX space, which is orthogonal
to $\Omega$. Work modulo one-site gradients that sum
to zero on a ring.

1. On XX and YY, uniform group rings have all labels
   free. Thus the two restrictions are a common scalar
   plus one-site gradients. Indeed every term in a
   product Pauli basis nontrivial at both ends has to
   vanish separately, then the two one-site parts
   have to cancel. Remove these by a group-diagonal
   gradient and a constant. In a separated layout
   the remaining group-preserving action on allowed
   XY and on the pure wall must be opposite scalars.
   Remove them by another group gradient. Terms on
   $Q$ or connecting $Q$ to allowed XY can remain.
2. The $YY\to XX$ block must vanish. Applied to the
   last Y of a head $c$ and the first free Y, it
   shifts the boundary two positions. No other bond
   can have that group change. Testing against a new
   head $b$ contracts one input and one output of the
   block by $c,\bar b$ with the remaining bits free.
   Choose both matrices invertible in $\mathcal C$.
   Such an element exists by using an off-diagonal
   swap in singular bases for $Q$. Hence every entry
   vanishes.
3. On the allowed boundary the one-site right shift
   from $XY\to XX$ and $YY\to XY$ has to vanish.
   In [direct realignment](ERROR.md#orthogonal-residual)
   this reads $L B+A R^\dagger=0$. Both $L,R$ have
   full column rank. Thus $A=L C$, $B=-C R^\dagger$
   for a common two-by-two matrix $C$. In physical
   order this is the same Y-to-X flip on the second
   site with spectator X and its negative on the first
   with spectator Y. Subtract that onsite gradient
   and its adjoint **on all groups**, allowing the
   wall coefficients to change. The only remaining
   such terms are
   $$
               (|a\rangle_{XX}+|b'\rangle_{YY})\langle Q|
                                      +\mathrm{h.c.}            \tag{16}
   $$
   with two free matrices $a,b'$.
4. The other one-site flips involve the wall. They
   have exactly the form $F,G$ in (8) and obey (9)
   by vanishing of the regular wall shift. The only
   other two-site group change is a wall-head swap.
   It can connect the wall to $w$ and to $Q$.

These tests use long runs, available by hypothesis.
They remove terms from the full **sum**, including on
the intermediate spaces, and exhaust all group blocks.

## Extra paths

In a two-move contribution to the selected shift, a
group-preserving move can pair with a one-site flip.
After the reductions it can only tilt the allowed
boundary into $Q$ before the flip, or undo that tilt
at the new boundary after the flip. Both contributions
are direct, respectively from acting on the old and
new head bonds. The intermediate has one isolated
wrong head of unit cost. A swap into or out of $Q$
cannot take part in the swap-flip routes, since the
swap there either consumes the initial allowed head
or creates the final one.

For the left intermediate $X\Omega YY$ of (12), (16)
can erase the singleton by acting on the **left**
external XY pair instead of on $\Omega$. For the right
intermediate $XX\Omega Y$, (16) can create the singleton
using the **right** external pair. These give all new
terms. They can interfere with the former paths.

Use the [two costs](VIRTUAL.md#two-intermediate-patterns)
$A,B$ and diagonalize the left spectator cost $A$ with
eigenvalues $\lambda_i$, $i=+,-$. Write
$K_i=(B+\lambda_i I)^{-1}$. Suppress the common factor
$-\langle w,c\rangle$ on the input head, where $c$ runs
over the input basis. At spectator input $i$, output $j$,
the left path gives the following matrices on the bits,
indexed by output head $b$.
$$
      M_{ji}(b)=
           (\delta_{ij}G+\sqrt{\lambda_i}\,a_j u_i)\bar b K_i .
                                                               \tag{17}
$$
Here $a_j$ is a column on the output bit and $u_+,u_-$
are orthonormal row vectors. Indeed the extra contraction
at this end is $a_{jk}(\bar Q\Omega)_{il}$ with $k,l$
the new X labels. If $U$ diagonalizes $A$, the two rows
of $U^t\bar Q\Omega$ have Gram matrix
$\operatorname{diag}(\lambda_i)$. The columns $a_j$
are the corresponding slices of the rotated $a$.
This proves (17). For the right path take the adjoint,
reverse spatial order and interchange group names. It
has the same form, with costs exchanged up to conjugation
and a base matrix of singular values those of $F$.
Directly the extra contraction uses
$\bar\Omega Q$ on the right with the two exterior indices
reversed. Its spectator rows after taking the adjoint
have the required Gram by the formula for $B$.
The two paths have independent spectator traceless
parts, so their squared errors add.

The [uniform matrix estimate](TRADEOFF.md) proves (15).
For exact zero error, the off-diagonal spectator entries
of (17) force both $a_j$ zero since $K_i$ is invertible
and the allowed head subspace has codimension one.
The same applies on the other side. This reduces to
the exact conclusion of (10).

## Checks

Run `python3 complete.py` with NumPy, about one second.
The [script](complete.py) compares (17) and its right
counterpart with all intermediate group patterns for a
literal five-site calculation, including independent
wrong-head tilts and swaps. It subtracts only direct
spectator-independent contributions in this comparison.
The remaining tests check the uniform bound across 200
complex examples. [Output](complete.txt). Codex GPT-6,
2026-12-19. No independent review.
