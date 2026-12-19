# A fixed wall and an exact edge walk on the same four states

**[Proved, unrestricted finite-ring limits.]** A one-site
translation-invariant Hermitian nearest-neighbour interaction
on $0,1,C,W$ has the following features together.

* Its entire zero space in the limits below consists of bits
  and disjoint $0CC0$ walls. All choices and all spacings,
  including the all-bit sector, are allowed.
* A moving head consists of $Cs$ for a bit $s$. Its two
  species can cross every data bit by the [edge reader](EDGE.md#edge-read-and-far-turns).
  The walls are conserved even with multiple heads.
* The gap above the zero space of the limiting operator is
  at least $m-2(w+g)$ for $m>2(w+g)$, $w,g>0$.

The bulk reader is now compatible with selecting actual
guarded walls. Obtaining prescribed spacing, the recorded
two-head source and the far-end terms of the conditional
crossing result remain separate problems. No interacting
central charge follows here.

## Four-state bond

Use the $a_{sx},b_{sx}$ of [the edge walk](EDGE.md#edge-read-and-far-turns).
Let $f_s=a_{s1}-a_{s0}$, $F=\left(\begin{smallmatrix}
 f_0&f_1\\-f_1&f_0\end{smallmatrix}\right)$,
$d^2=f_0^2+f_1^2>0$. The second row is free up to
compensation in the walk. Its use here is to give full
rank in a contact test. Put
$$
 k_{usx}=b_{sx}[u=1-x]-F_{1s}[u=x=1],\qquad
 \langle q|=\langle C1|+\langle CC|.
$$
Sum bond terms with the previous counting conventions.
All indices in the following sums run over the two bits.
$$
\begin{aligned}
 Q&=N_W+N_{CW}+N_{WC},\\
 A&=-r\sum_{ys}F_{ys}|yW\rangle\langle Cs|
                      +2r^{3/2}|CW\rangle\langle1C|,\\
 B&=r^{-1}|W1\rangle\langle C1|
                  -r^{-3/2}\sum_{usx}k_{usx}|Wu\rangle\langle sx|,\\
 T&=r|WW\rangle\langle q|,\\
 H&=U Q+\sqrt U(A+B+T+\mathrm{h.c.})
       +r^2d^2(N_{C0}+N_{C1})+2r^3N_{1C}+\tfrac12 r^2|q\rangle\langle q|\\
   &\quad+\sum_s a_{s0}(|0C\rangle\langle Cs|+\mathrm{h.c.})
                        +m(N_C-2N_{CC}).                           \tag{6}
\end{aligned}
$$
Take $U\to\infty$ and then $r\to\infty$ on every fixed
ring of length at least five. There are five displayed
parameters including scale. At generic values (6) has
17 reversible matrix-unit pairs, six diagonal bond
entries and two site prices. For example the ratio of
$1C\to CW$ to $C1\to WW$ is $2\sqrt r$, unchanged
by constants, bond gradients or common scale. This
model still has a large microscopic hierarchy.

## Three positive tests

Eliminate nonzero W number at bounded energies. As
$Q\ge N_W$, the correction on words without W is
the negative Gram form through $Q^{-1}$ on the high
space, up to $O_{L,r}(U^{-1/2})$. The one-W channel
has weight one divided by one plus the number of
C neighbours of W. Two consecutive W's have weight
$1/(2+k)$ for $k$ exterior C's. The two-W image can
only return on its own bond.

After adding the counterterms the following high
operator remains, with $N_{C\{0,1\}C}$ counting both
middle bits. The last sum is over bonds $i$ with $k_i$
the number of C's on the two exterior sites.
$$
 R_r=\tfrac12 r^2d^2 N_{C\{0,1\}C}+\tfrac23 r^3 N_{1CC}
       +r^2\sum_i\left(\tfrac12-\frac1{2+k_i}\right)
                         |q\rangle\langle q|_i .                \tag{7}
$$
Indeed for the first part of $A$ the charge is one
or two, and for its second part two or three. Their
outputs are orthogonal. The same-bond $B$ correction
is $O_L(r^{-2})$. The mixed one-W terms come from
$A$ to the left and $B$ to the right. They are the
following moves, with adjoints, up to $O_L(r^{-1/2})$.
$$
 \begin{array}{c|c|r}
 Cs1&yC1&F_{ys}\\
 1Cu&Csx&k_{usx}\\
 1C1&CC1&-\sqrt r
 \end{array}                                                    \tag{8}
$$
In the second and third rows the denominator is two.
In particular the leading off-space entry is smaller
than $r$.

All three terms in (7) are positive. The first two
remove $C0C,C1C,1CC$. On an amplitude with $CCC$,
the last test on its first pair sets the sum of the
amplitudes on $CCC,C1C$ to zero. Hence $CCC$ is
absent. Applying the same test to the last pair now
removes $CC1$. Conversely none of the three terms
sees a word avoiding these five triples. This is
exactly the word space $P$ in which every C run is
a singleton or a dimer, all runs have at least two
bits between them, and every dimer has 0 on both
sides.

For $r\ge1$ one has $R_r\ge r^2 R_1$, with $R_1$
strictly positive off $P$ on the fixed ring. The
last row of (8) vanishes in $P$, and even its second
return costs $O_L(1/r)$. This proves by the Schur
complement and inertia that all bounded levels
converge to the compression of the remaining terms
and that the rest tend to positive infinity. There
is no exchange of the ring and penalty limits.

## Compressed dynamics

In $P$ the direct move $Cs\to 0C$ has a following
bit since $CsC$ is absent. Its reverse on $0CC$
would lead to just such a forbidden word. On triples
the first two rows of (8) combine with the direct
term to give exactly [walk (3)](EDGE.md#encoding-both-head-species-as-c-followed-by-a-spin).
The $F_{1s}$ term cancels. A move by the last C in
a dimer would leave two C's separated by one bit.
A reverse move by its first C lacks a following bit.
By Hermiticity no move forms a new dimer either.

Thus the mass term counts $m$ per singleton. Each
singleton has absolute row sum at most $2(w+g)$ from
the walks, proving the gap and the stated kernel.
Take a gap between dimers of the form
$$
              CC\,0\,d\,x_1\cdots x_j\, C s\,
                            x_{j+1}\cdots x_n\,0\,CC .
$$
The additional bit $d$ and all $x_i$ are unrestricted.
Exactly $0\le j\le n$ is allowed with the indicated
boundary bits held fixed. Crossing $d$ or the last
0 would violate the one-bit exclusion. Every step
within this path survives with both species and
all data choices. The same reasoning works
independently in different gaps.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 wall.py` with the standard library in
about a second. The [code](wall.py) checks all
9720 input columns with no W from lengths 5 to 8
at $w=5,g=3$. It compares all positive powers with
(7) and the leakage test, propagates the amplitude
constraints to recover the word kernel, and compares
the entire compression at order one including wall
conservation. It uses integer arithmetic after
clearing denominators. [Output](wall.txt).
