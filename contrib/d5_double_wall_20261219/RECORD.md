# A bond penalty which distinguishes the two half releases

## Statement and limits

**[Proved, fixed-ring reduction.]** Start from the
[double wall](README.md) at $L\ge7$, with the same symbols,
and choose
$$
 \lambda=99/100,\quad
 a=(2-\lambda^2)^{-1},\quad b=2/(4-\lambda^2),\quad
 p=188/55,\qquad \rho=p/(a-b).
$$
Use the two-site operator $V_0=|AB\rangle(\langle0W|+\langle W1|)$.
Add to (1), summing on every bond,
$$
       \sqrt{UM\rho}\,(V_0+V_0^\dagger)+M\rho a\, V_0^\dagger V_0.
                                                               \tag{2}
$$
The product here is **on a single bond**. These are three
more reversible supports including $0W\leftrightarrow W1$
and two diagonal pair entries. No new free parameters are
required. The large coefficient $\rho\simeq10.742$ is fixed.

After the first two eliminations the low penalty in units
of $M$ is $F+\rho R$. Its kernel is the previous code with
exactly one further restriction. Two **bare** WW's may no
longer share a bit. There is a length-independent positive
gap in this penalty. In particular, on each fixed ring taking
$s\downarrow0$ then $M\to\infty$ again gives the compression
of $K$, now to the smaller code.

Four particular singly released markers are exact eigenvectors
of this penalty with costs
$$
 \begin{array}{c|cc}
       &\text{word}&\text{cost}\\\hline
  \text{left}& A1WWB & p\\
              & B0WWB & 2p\\
  \text{right}&AWW0B & p\\
               &AWW1A & 2p.
 \end{array}                                                  \tag{3}
$$
Here the word outside the displayed segment is composed of
bits and intact $AWWB$ markers, with bits immediately outside
the segment and no adjacent C's. The two costs differ even
though all fully released $s\,d\,WW\,e\,t$ with $s,t\in C$
between bits have **zero** penalty. This is useful for
correlating two emitted heads.

## Reduction to small connected matrices

Denote the translated sum of $V_0$ by $Y$. With $M$ fixed
the extra term has norm $O_L(\sqrt U)$ and has zero
compression at that order to $P_1$. The first high inverse
gives the additional term
$$
 M\rho P_1\left(a\sum_i (V_0^\dagger V_0)_i
                      -Y^\dagger D_1^{-1}Y\right)P_1 .
$$
The inverse is on the complement of $P_1$. Indeed the
inverse correction between the new endpoints is
$O_{L,M}((N+\sqrt U)/U)$, and the cross with the old
couplings costs at most $O_{L,M}(N/\sqrt U)$. Both vanish.
This bounded addition at fixed $M$ passes to $P_2$ by
compression in the second elimination, giving $M\rho R$.
All statements below concern the resulting operator on
regular words in $P_2$.

A trigger means $0W$ or $W1$. Replace it by AB. For a fixed
image use the sum of the input amplitudes over its regular
preimages on that bond. The counterterm pays $a$ times
the squared modulus of this sum. The images are grouped
by the connected components of the high moves
$BW\leftrightarrow WA$. The return on the image amplitudes
is minus the appropriate principal submatrix of the inverse
on that component. Here is the exhaustive list.

* **No exterior W.** The new AB is isolated as a violation,
  so the return coefficient is one. The original W of
  either trigger is a singleton.
* **Exactly one exterior W.** For a W on the right the
  component is $ABW\,y\leftrightarrow AWA\,y$. The initial
  regular word forces $y\ne A$. The two diagonal entries
  are 2 and $1+[y=B]$ with off-diagonal $\lambda$. With
  $y\ne B$ only the first word contains AB. Its inverse
  entry is $a$, so the contribution cancels exactly.
  When $y=B$, the two words both have an AB image possible,
  and inverse diagonal entries $b$. The inverse has norm
  $1/(2-\lambda)$. All preimages here involve singleton W's
  or a length-two W run with just one C flank. Explicitly
  $ABWB$ can come from $0WWB$ or $W1WB$, and $AWAB$ from
  $AW0W$ or $AWW1$. Keep only regular inputs. Reflection
  with $A,B$ and $0,1$ exchanged gives the other orientation.
* **Two exterior W's.** Start on $WABW$. The other states
  are $BWBW,WAWA,BWWA$ by the two independent switches.
  The starting diagonal is 3 and the others are at least 2.
  Each switch edge has weight $\lambda$. An extra AB at
  either exterior end of a switched word cannot supply a
  return. Two disjoint hard pairs still need to be removed.
  Only $WABW$ supplies an image. Lowering the other three
  diagonals to 2 gives the upper bound on its inverse entry
  $$
       c_0=\frac{2-\lambda^2}{6-5\lambda^2}<a .
  $$
  This follows by eliminating the opposite corner and then
  the two middle vertices of the square. Extra positive
  diagonals decrease the inverse.

For the last case the predecessor of the left W cannot
be B and the successor of the right W cannot be A in a
regular input. The two substitutions create no further
switches outside the square. In the one-sided case the
other exterior is not W, and the new A or B next to it
creates no further switch either. These observations also
show that distinct listed components do not join elsewhere.
An AB at which an inverse acts must disappear with all
remaining violations. This accounts for overlapping outputs
without assuming that each first move has a unique inverse.

## Uniform gap and shared bits

Call a W run bad if it fails the [previous test](README.md#run-comparison),
counting an all-W ring as one bad run. Write $J$ for their
number. Since $F\ge J$, it suffices to bound the negative
part described above. The first two cases cost at worst
$-(1-a)$ times the squared sum for each image, since
$1/(2-\lambda)\le1$. Each sum contains at most two terms.
Every trigger in a possibly negative component uses a
bad run, and every such run has at most two end triggers.
Thus the total negative contribution to the quadratic
form is bounded below by $-4(1-a)J$ in operator order.

The remaining contributions are positive squares with
coefficient at least $a-c_0$. On words with no bad runs
a shared bit between bare dimers gives exactly one such
trigger. It is on the right dimer for 0, the left for 1.
The alternate preimage has a singleton and a triple.
No two good preimages occur in the same square. A good
word has zero expense exactly when it has no shared bit.

For a quantitative estimate put
$m=1-4\rho(1-a)>0.161$ and $d=\rho(a-c_0)>0.568$.
Retain $mJ/2$. Assign $m/4$ per bad preimage squared
amplitude to each shared-bit square which has a good
preimage. This uses at most $mJ/2$, by the same two
ends count on the bad preimage. For good amplitude $u$
and bad amplitude $v$ we have
$$
      d|u+v|^2+(m/4)|v|^2\ \ge\ \frac{dm}{4d+m}|u|^2.
$$
This proves the claimed gap, at least
$\min(m/2,dm/(4d+m))$. In the absence of a shared bit
and bad run every trigger cancels in the one-sided case.
This proves exact annihilation on the stated kernel.

## Correlation of the releases

The first and third rows of (3) have no trigger. On
$B0WWB$ the first trigger gives $BABWB$ with the
$ABWB$ component above. The same-bond alternative would
give BW, and either opposite-bond alternative would
leave BA. All are absent in $P_2$. Only the diagonal
$a-b$ survives. Reflection with both exchanges gives the
other stiff row. The common $F$ charge is $4-32/55=p$.
The choice of $\rho$ proves (3).

**[Proved implication, conditional on the remaining source
moves.]** Suppose a subsequent interaction can implement
the two alternatives at each end of $1AWWB0$ with the
same amplitude in either order. Use $1A\to A1,B0$ on
the left and $B0\to0B,1A$ on the right, with modulus
one on the cost-$p$ option and $\sqrt2$ on the cost-$2p$
option. Then the two orders returning through (3) to the
paired release have total squared weights, in A,B order,
$$
 \frac4{p^2}
    \begin{pmatrix}9/8&1\\1&9/8\end{pmatrix}.
$$
Indeed for left and right costs $x,y$ the square is
$xy(1/x+1/y)^2/p^2$. Each head has a balanced marginal
and the species correlation is $1/17$. The two bits are
orthogonal physical records if the subsequent propagation
preserves them. The calculation supplies the nonproduct
denominators. Guard-bit selection, the two release moves,
contact potentials, reading and turning still require a
compatible physical implementation. No transfer to a
microscopic central charge follows.

## Checks

Run `python3 record.py` here with NumPy, about five seconds.
The [enumeration](record.py) builds the entire high graph
from each trigger on regular necklaces of lengths 5–9. It
checks annihilation off shared bits in the original kernel,
the shared-bit charge and possible outputs, then the four
half releases with several exterior words. Exact fractions
check the gap margins and the $1/17$ contrast.
[Results](record.txt). Codex (GPT-6), 2026-12-19.
No independent review.
