# Keeping both matched markers fixed under ordinary hops

**[Proved, three fixed-ring limits.]** There is a modification
of the [five-state bond](README.md) with exactly the same
matched word space. Both species can hop through arbitrary bits
with amplitudes depending on the bit and species. **Every**
marker stays fixed under these ordinary hops, with no ban on
$B d A$. The proof is for a uniform Hermitian nearest-neighbor
Hamiltonian on rings of length at least four. Take $U$, then
$M$ to infinity, then $r\downarrow1$ with $r>1$ close enough
to one. This implements motion, leaving release, reading and
the charge count as separate questions.

## A family converging to constant bulk amplitudes

Keep the structure (1). Replace the one-W diagonal cost on
$xW$ by $d^l_x$, on $Wx$ by $d^r_x$, with
$$
\begin{array}{c|cccc}
 x&0&1&B&A\\\hline
 d^l_x &1/r&r&a&1/2\\
 d^r_x &1/r&r&1/2&a
\end{array}
\qquad a=1/8 .
$$
Write $d_i$ for the common value on bits, $s=r+1/r$,
$Q=1+as+a^2$, $x_*=2,z=Q/4$ and
$$
 b=a-\mathrm i,\qquad
 \chi=\frac{x_*-a-\mathrm i}{z-a+\mathrm i},\qquad
 k=b+\chi\bar b .
$$
Take the smaller-modulus root $u$ of
$u^2+ku+\chi Q/2=0$, and set
$y_*=u+b$, $w=\overline{Q/(2u)}+b$.

Use in the source and counterterms the new table
$$
\begin{array}{c|cc|cc}
 j & L_j & R_j & l_j & r_j\\\hline
 i\in D&(d_i+\mathrm i,d_i+\mathrm i)&(0,0)&d_i/2&1/(2d_i)\\
 B &(x_*,z)&(0,0)&a/2&-\\
 A &(0,0)&(y_*,w)&-& (s-a)/2+y_*+\bar w .
\end{array}
$$
For the complex coefficient $r_A$ the entry changing B to A
next to A gets $c_A c_B r_A$ and the reverse gets its
conjugate. All the other $Z$ rows retain their previous form.
Use
$$
      c_B^2=\frac{Q}{4(Q/2-|u|^2)},\qquad
      c_A^2=\frac{1}{4(1/2-z^2/Q)}.
$$
Compute $q,h$ as in the [original table](README.md#physical-interaction)
with the **absolute square** and the oriented denominator
$d^l_i+d^r_j$ at exterior letters $i,j$. Replace $1/8$ in
$p_{BA}$ by $1/(2r)$, and $7/16$ in both other prices by
$2-1/(4r)$.

The same Schur calculation applies. For the off-diagonal
identity use $(L_{iB}+R_{jB})\overline{(L_{iA}+R_{jA})}$.
For bits on both sides it reduces to
$(d_i^2+1)/(d_i+d_j)=(d_i+1/d_j)/2$. With B on the left
use $x_*z=Q/2$. For a bit on the left and A on the right
use
$$
 (d_i+\mathrm i+y_*)(d_i-\mathrm i+\bar w)
       =(d_i+a+u)(d_i+a+Q/(2u)).
$$
In each of these cases $Q/(d_i+a)=s-d_i+a$.
At B and A the remaining condition is
$(x_*-a-\mathrm i)\bar w+(z-a+\mathrm i)y_*=0$,
exactly the quadratic equation for $u$.

Here are details of positivity near one. At $r=1$ the
smaller root is in the disk of radius $10^{-6}$ about
$-0.179332+0.550704\mathrm i$. Indeed the polynomial at
that rational center has modulus below $9\,10^{-7}$,
the derivative has modulus above $1.8$ and the product
of the root moduli exceeds 1.3. Comparison with the linear
term on the circle gives the claim. Substitution of that
disk (bounding each real coordinate by the stated radius)
gives
$$
\begin{array}{c|cc}
 & B&A\\\hline
 c_s^2 &(1.06,1.07)&(.59,.60)\\
 \text{two equal letters between bits} &(14,16)&(1.4,1.5)\\
 p_{ss}+h(sss)&(12,13)&(1.6,1.8).
\end{array}
$$
The BBA and BAA costs both tend to $49/36$. These strict
bounds or positivity persist by continuity. For the vanishing
costs put $\delta=r-1/r$. The choice of the squared amplitudes
gives exactly
$$
 h(0BA)-h(1BA)=h(BA0)-h(BA1)=\delta/4 .
$$
For the first use the difference quotient of
$|d+a+u|^2/(d+a)$ at $1/r,r$, equal to $1-|u|^2/Q$.
For the second the quotient of $z^2/(d+a)$ is $-z^2/Q$.
Consequently the two matched BA records have cost zero and
the mixed ones $s/4-1/s>0$. $0BBAA1$ has price zero by
construction. Switching its first guard from 0 to 1
increases the cost, since
$d/2-(d^2+1)/(d+1/2)$ has derivative $1/18$ at one.
Changing its second guard to zero increases $1/(2d)$.
The estimates on extra run letters now complete the same
classification as before. In particular $r$ must approach
one **after** the projection.

## A local prescription for bulk entries

For any desired table of rightward hops $s i\to j t$ with
complex entries $D_{si,jt}$ ($s,t$ species and $i,j$ bits),
write
$$
 m=(1+\mathrm i)/2,\qquad
 v_s(x,y)=(L_{xs}+R_{ys})/(d^l_x+d^r_y),\qquad
 \lambda=v_A(B,1)-m,\quad \rho=v_B(1,A)-m .
$$
Both denominators used below stay nonzero since the limits
of $\lambda,\rho$ are $-7/32-\mathrm i/2$ and
$(1+a+u)/(1+a)-m$ respectively. Define
$$
     l_{ijt}=\frac{D_{Ai,jt}}{c_A\lambda},\qquad
     r_{sij}=\frac{D_{si,jB}}{c_B\bar\rho}.
$$
Add $\sqrt{U/M}(Y+Y^\dagger)$, where $Y$ is the sum of
$$
   \sum_{ijt}\bar l_{ijt}|W i\rangle\langle j t|
       +\sum_{sij}r_{sij}|j W\rangle\langle s i|
$$
over bonds. Include in $K$ the direct rightward entries and
their adjoints
$$
             D_{si,jt}+c_s m l_{ijt}+c_t\bar m r_{sij}.
$$
This introduces no longer supports. For arbitrary entries
there are at most sixteen reversible pairs in $Y$ and
sixteen direct ones. For only the four species- and
bit-preserving amplitudes the counts are four and at most
eight. The additional parameter $r$ and shrinking constraint
gap remain costs. The four real signed ordinary amplitudes
can be tied to a single scale.

After the $U$ elimination the two $Y$ insertions together
give $O_L(1/M)$ at fixed $r$. The cross term with $V$
keeps only its one-W rows. It gives the exact correction
$$
       -c_s v_s(x,i)l_{ijt}-c_t\overline{v_t(j,y)}r_{sij}
$$
on $x s i y\to x j t y$. There is no other orientation
of the cross term except the adjoint, since a single W must
be removed at its actual site. This correction has bounded
norm at fixed length, so the $M$ elimination just compresses
it together with $K$.

For a permitted input and output, a carrier at $x$ requires
$xs=BA$. Indeed removing the end of a long marker leaves
a forbidden three-run. Likewise a carrier at $y$ requires
$ty=BA$. With a bit at $x$, $v_s(x,i)\to m$ and with
a bit at $y$, $v_t(j,y)\to m$. Thus the full limiting
entry is
$$
        D_{si,jt}\left(1-{\bf1}_{x\in C}-{\bf1}_{y\in C}\right).
                                                                    \tag{3}
$$
When $s=t$ the two indicators cannot both be one. This
proves the ordinary-hop assertion, including the choice
$D_{Ai,iA}=-(-1)^i$, $D_{Bi,iB}=-1$. The motion of one
singleton on a tape with a fixed guard at either end is
the full open walk on the intervening bits. A hop through
a guard would have to change a marker or leave the word
space. No hop on a bulk bit changes a guard.

## A limitation for species-changing reads

The rightward row with $s=B,t=A$ also preserves all markers.
For $s=A,t=B$ a double contact is possible and (3) gives
the **negative** bulk amplitude. For example, on a six-site ring
$1BA1A0\to1B0BA0$ has permitted endpoints. The dimer has
shifted by two sites. This prevents blindly importing the
full [edge read](../edge_readout_20261219/README.md) into
fixed marker sectors.

Run `python3 walking.py` here, about one second using the
standard library. The [script](walking.py) checks complex
cross terms, positive run costs near the limit and all
allowed ordinary and species-changing moves on rings
through length nine up to rotation. Counts refer to the
combined set of rightward ordinary and flip hops.
[Output](walking.txt). Codex GPT-6, 2026-12-19.
No independent review.
