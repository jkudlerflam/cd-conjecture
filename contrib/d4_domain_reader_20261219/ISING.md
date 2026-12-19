# An Ising interaction between wall spins through an entire tape

**[Proved, fixed-ring reduction and leading band.]** For
every $n\ge1$ a variation of the [two-state walls](CONTACT.md)
selects a tape of $n$ bits and generates a ferromagnetic
interaction between its two wall spins. The interaction
survives with a sufficiently small positive bit-changing
hop. With ordinary hopping it has order $n^{-4}$ in the
second-order operator. One adjustable field gives a
leading Ising theory with chiral Virasoro charges
$c_L=c_R=1/2$ for every $n$. This is **one mode**.
The bits themselves acquire a gap here. The result tests
how a gapless band can couple across the four-state walls.
It does not prove a microscopic CFT at fixed couplings or
a charge growing with the tape length.

## Bond

Keep all notation from [the contact calculation](CONTACT.md).
Use $w=1$, $g\ge0$, $\chi=H_0$ and the same $V$. Write
$P_{++},P_{--}$ for the projectors onto $Y_+X_+$ and
$Y_-X_-$. Use the following bond, repeated on all sites,
with the onsite term split evenly:
$$
\begin{aligned}
 H={}&U\left[P_{XY}(1+\sigma_z\otimes\sigma_z)/2
                   +P_{++}+2P_{--}\right]
       +\sqrt{Ut}(V+V^\dagger)+\tfrac57 t |H_0\rangle\langle H_0|\\
   &+K_{\rm walk}+\mu P_{YX}+|H_1\rangle\langle H_1|\\
   &+t^2\left[N_1-h P_{YX}(\sigma_z\otimes\sigma_z)\right].
\end{aligned}                                                       \tag{6}
$$
$N_1$ is the onsite projector onto $X_1,Y_1$ and
$K_{\rm walk}$ is [table (1)](README.md#physical-interaction).
Use the midpoint $\mu$ from the ordinary path there
at the chosen $n$. Take $U\to\infty$ followed by
$t\downarrow0$ at fixed $g$ and fixed $L=(n+4)J$, $J\ge3$.
Use $g=0$ or $0<g$ sufficiently small depending on $n$.

The parameters after choosing units are $U,t,g,\mu,h$,
of which the last two are prescribed at criticality.
For generic positive $g$ the original basis has 18
reversible bond entries (six from $P_{++}+2P_{--}$,
four from $V$ and eight walks), eight diagonal bond
entries and two onsite projectors. There are four fewer
walks for $g=0$. The simultaneous two-spin exchange
$Y_0X_0,Y_1X_1$ relative to the first walk at $s=0$
has magnitude ratio $3U/4$, unaffected by a common scale,
constant or telescoping gradient.

## The contact prices

Label a wall by $z=+1$ on $Y_+X_-$ and $z=-1$ on
$Y_-X_+$. The last spin product in (6) acts on YX
and flips the wall. In the four-coordinate inverse
of [the contact proof](CONTACT.md), the middle YX
now costs one at $00$ and two at $11$. A left contact
costs $a=1$ when the left wall has $z=+1$ and $a=2$
when it has $z=-1$. A right contact has the opposite
assignment $b=2,1$ for $z=+1,-1$. This follows by
flipping respectively the second and first x-basis
spin of an allowed wall. A missing contact uses zero
for that variable. Hence the inverse entry is
$$
 R(a,b)=\left(2-u-\frac{u^2}{3+a+b-u}\right)^{-1},\qquad
 u=\tfrac14\left(\frac1{1+a}+\frac1{1+b}\right).
$$
The inverse matrix preserves the wall labels on return.
In particular $R(0,0)=5/7$. Write
$$
 d+\delta=5/7-R(1,0)=27/322,\qquad
 d-\delta=5/7-R(2,0)=17/161,
 \qquad \delta=-1/92.
$$
Thus on every nonempty tape between spins $z,z'$,
species zero sees two endpoint potentials
$$
             l=t(d+\delta z),\qquad r=t(d-\delta z').
$$
An empty tape has the bounded positive price
$t(5/7-R(a,b))$ on species zero. These are all the
contact terms at this order. The $t^2$ terms in (6)
simply compress. Each XY or YX pair contributes one
to the compressed $N_1$ and the remaining term counts
the ones in the physical data at each head position.

## Expansion at the chosen length

At $t=0,g=0$ the species-one price leaves the entire
[spacing comparison](README.md#choosing-any-length-with-g0)
unchanged. Species zero carries the unique lowest path
orbital for each data word. For sufficiently small $g$
the same layouts win, by the row bound $2g$ and the
slope estimate of [the open windows](SPECTRUM.md#explicit-open-windows).
With the wall labels fixed every cell can be treated
separately through the contact order. The other layouts
have a positive gap at fixed length at $t=0$ and do not
mix under these compressed terms.

Let $E(l,r)$ denote the price-free bottom of one selected
path with the two endpoint potentials and the species-one
price. For all small $l,r,g$ this is a single analytic
level of multiplicity $2^n$. Indeed in the prefix gauge
each diagonal is a scalar plus a multiple of $Z_c$.
The [Clifford elimination](SPECTRUM.md) is unchanged in
form if the scalar and mass are different on each site.
Each terminal Schur determinant is a $2^n$-th power of
a rational function by the two signs of a Clifford vector.
The whole characteristic polynomial is therefore also
a $2^n$-th power, since every zero and pole has multiplicity
divisible by $2^n$. At $l=r=g=0$ the lowest level has
exactly that multiplicity and a gap. Continuity and
the analytic spectral projection give the claim locally.
Reflection interchanges $l,r$ without changing the
spectrum, since in reverse order the edge generators
have identical Clifford relations. The scalar and vector
recursion uses just these relations.

Taylor expand the sum of $E(l,r)$ around zero potentials.
The two first derivatives agree, and so do the two pure
second derivatives. Terms linear in either spin telescope
on a ring with the stated opposite contact signs.
The remaining spin-dependent term at order $t^2$ is
$$
       -J_n(g)\sum_i Z_i Z_{i+1},\qquad
       J_n(g)=\delta^2 E_{lr}(0,0).                              \tag{7}
$$
Here $Z_i$ denotes the wall sign. This computation of
the operator follows by identifying the perturbed path
ground spaces by analytic isometries equal to the
identity on the initial ground spaces at $t=0$. With
static wall signs the operator is scalar on each such
product. The additional $t^2$ terms require only their
$t=0$ compression. Thus the wall flip gives $-h\sum X_i$
in the same coefficient. The tape part of $N_1$ is a
separate sum of single-cell operators. At $g=0$ each is
just the number of data ones, with a unique minimum and
gap one. The gap remains positive by continuity at
fixed $n$ for sufficiently small $g$. The remaining
errors after subtracting the common scalar and dividing
by $t^2$ vanish at fixed length by the gap and finite
matrix perturbation theory.

## Sign and size of the coupling

At $g=0$ use the ordinary species-zero path of $k=n+1$
vertices. Let $\theta=\pi/(k+1)$, $\lambda_1<\cdots<
\lambda_k$ its eigenvalues and
$q=2\sin^2\theta/(k+1)$ the squared ground amplitude
at either end. For the path matrix $A$ with hopping $-1$
the end-to-end inverse entry of $A-\lambda_1+s$ is
$1/\prod_j(\lambda_j-\lambda_1+s)$ by cofactors.
The residue is $q$ and the finite part is
$-q\sum_{j>1}(\lambda_j-\lambda_1)^{-1}$.
Differentiating the normalized ground eigenvector in
the two endpoint directions, or using the reduced
resolvent, therefore gives
$$
 E_{lr}=2q^2\sum_{j>1}\frac1{\lambda_j-\lambda_1}
       =\frac{6\cos\theta\sin^2\theta}{(k+1)^2}.
$$
For the last equality the product is
$U_k(\cos\theta+s/2)$, where $U_k(\cos x)=
\sin((k+1)x)/\sin x$ by the path recurrence. Its
logarithmic derivative after removing the zero at
$s=0$ is $U_k''/(4U_k')=3\cos\theta/(4\sin^2\theta)$
there, by differentiating the sine formula.

Consequently $J_n(0)>0$ and $J_n(0)=\Theta(n^{-4})$.
The sign persists at small positive $g$ for each $n$.
Use $h=J_n(g)$ in (6). The wall chain in the first
nonscalar coefficient is the critical transverse-field
Ising chain. In the usual Jordan–Wigner representation
the two Majoranas per cell have consecutive couplings
$h,J_n(g)$ and dispersion $2|h-J_n(g)e^{ik}|$.
At equality there is a single linear Majorana cone
giving the stated leading charge. Translates of the
layout do not add independent modes.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 ising.py` here with NumPy, under a second.
The [script](ising.py) checks all nine contact costs on
six sites. For $1\le n\le5$ it evaluates the mixed
derivative by the reduced inverse, the gap of the data
field and (7) at $g=0,1/4,1$. [Results](ising.txt).
The two larger settings test the local expressions only.
They are not certificates of spacing.
