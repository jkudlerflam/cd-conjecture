# A fixed-coupling bound on the physical marker energy

**[Proved, independently checked.]** Fix a target spacing $n\ge1$ and $p=n+3$. Use the seven-letter bond of the trimer construction with $a=4$, $D\ge1$, $0<w\le1/2$, and

$$
g=t,\qquad U=t^{-12},\qquad h=t^{-3},\qquad \lambda=t^5,\qquad
\tau=\lambda^2 h^2/(4U^2)=t^{28}/4 .
$$

The field on a datum $1$ is $-e\tau g^2$. Allow one additional physical bond $i\chi\tau g^2 (|10\rangle\langle01|-|01\rangle\langle10|)$, including $\chi=0$. Write $d_- = \max(e,0)+|\chi|$, and take the wall chemical potential $\lambda^2/U+\nu\tau$. All counts below are diagonal operators in the physical word basis. $N_C$ counts the four head species. $N_1^{W}$ counts a $W$ with neither immediate neighbour equal to $W$, and $N_{WWW}$ counts triples with overlaps. Superscripts and subscripts in these counts refer to physical sites. [Physical bond and carrier trees](../d7_wall_compression_20261207/TRIMER.md)

For $0<t\le1/2$, set $q=4h^2/U=4t^6$. On the complete physical Hilbert space of every periodic ring of length $L\ge3$,

$$
 H_L\ \ge\ \tfrac14 N_C +\frac{\lambda^2}{U}N_1^{W}
      +\nu\tau N_W -\frac{16}{2-q}\tau N_{WWW} -d_-\tau g^2 L.                 \tag{1}
$$

For the packet comparison take the selector prescription $F_n=F(n,n)$, $\kappa=5B_n>0$, $3\nu=2F_n-\kappa p$ with $\nu>0$. Here $F_n$ is the $g=0$ diagonal inverse of the two-head tree at its source. For some $t_0(n,w,D,e,\chi)>0$ and all sufficiently large multiples $L$ of $p$, at every fixed $0<t<t_0$,

$$
 E_0(H_L)\le -\tfrac12\kappa\tau L.                                            \tag{2}
$$

The trial lies in the block with $3L/p$ nondata letters and additive charge zero. The upper bound applies both in this block and to the unrestricted ground energy. The hypotheses on $F_n,\nu,\kappa$ can be checked using the scalar selector. [Selector constants](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md)

### Paying for each physical transition

Reserve $qU$ of each $sW$ penalty, $s=A,B$. Completing the square on the bridge $sW\leftrightarrow Ws$ spends this amount on $sW$ and costs at most $h^2/(qU)=1/4$ on $Ws$. Summed over bonds, the latter count is bounded by $N_C$.

For a port target $X_s\bar s$, where $\bar s$ is the opposite ordinary species, assign the $U$ penalty of that head pair. If the next letter is $W$, also assign the remaining $(1-q)U$ on $\bar s W$. Each assigned head-head bond is used once. A bond $\bar s W$ can be assigned only to its immediately preceding express head. This pointwise allocation is valid on words with any number of heads. The two signed port targets are orthogonal. Complete a square against each target's diagonal, conditionally on the letter to its right. The negative diagonal on the $WW$ source is $2\lambda^2/U$ if the next letter is outside $W$, and $2\lambda^2/[(2-q)U]$ if it is $W$. The sum of these debits is

$$
\frac{\lambda^2}{U}\left[2N_{WW}-N_{WWW}+\frac q{2-q}N_{WWW}\right].
$$

The microscopic chemical term supplies $N_W\lambda^2/U$. The identity $N_W-2N_{WW}+N_{WWW}=N_1^W$ holds on every cyclic word. Finally, the walks, switches and conversion have absolute row sum at most $(2+1+|g|)N_C$ against onsite energy at least $4N_C$. The termination is nonnegative. The field and data exchange together are bounded below by $-d_-\tau g^2L$. Using $(\lambda^2/U)q=16\tau$ gives (1).

### A variational packet that keeps the bulk junction energy

Pin one datum to $0$ in the same position of the gap at the start of each packet. Consecutive pins are $mp$ sites apart for a packet of $m\ge3$ target cells. After compressing to the pinned letters, no off-diagonal term crosses a pin. Each remaining segment is an open tensor factor with the correct onsite costs. The all-zero payload target word $v$ in that packet has $m$ runs $WWW$. The $m-2$ interior runs have both neighbouring data intervals of length $n$ untouched by the pins, including when $n=1$.

Write $V$ for the unit signed port, $B$ for the unit bridge and $K$ for the count of high penalties in the packet. Let $Q_V$ project onto the fresh high source words in $Vv$. Include the following two orthogonal corrections to $v$.

1. Add $x_H=-(\lambda/U)K^{-1}Q_VVv$, where the inverse acts only on those source words. Each run has a trailing pair with high count one and an earlier pair with count two, each with two orthogonal orientations. Thus the high diagonal combined with the cross term to $v$ lowers its energy by exactly $3m\lambda^2/U$. This cancels the first part of the physical marker chemical term even on the two boundary runs.
2. Let $P_{\rm int}$ project onto the zero-penalty two-head trees emitted at the $m-2$ interior runs, on all-zero ordered tapes with the two source orientations. Let $H_2$ be their positive, $g=0$ carrier Hamiltonian. Add $x_L=(\lambda h/U)H_2^{-1}P_{\rm int} B K^{-1}Q_VVv$. At each included junction the vector $P_{\rm int} B K^{-1}Q_VVv$ contains both signed source orientations with factor $1/2$. Each uses a different species ordering. Distinct junctions have different remaining marker positions. The contribution from $H_2$ and the bridge cross term between $x_H$ and $x_L$ is $-2(m-2)\tau F_n$. The trial does not require an inverse for the neutral payload.

For fixed $m,n,D,w$, $\|x_H\|=O_m(t^{17})$ and $\|x_L\|=O_m(t^{14})$, with the other controls understood in these constants. In the high-high expectation the residual matrix after $UK$ has norm $O_m(h)$. Between the two source spaces the matrix after $hB$ has norm $O_m(1)$. Within $P_{\rm int}$ all bridges exit the zero-penalty space, and the correction to $H_2$ has norm $O_m(|g|+\lambda+\lambda^2/U+\tau)$. There is no direct bond from $v$ to $x_L$. These errors are $o_m(\tau)$, as is the effect of dividing by $1+\|x_H\|^2+\|x_L\|^2$. The normalized packet energy is bounded above by

$$
 \tau[3m\nu-2(m-2)F_n]+o_m(\tau)
     =\tau[-\kappa pm+4F_n]+o_m(\tau).
$$

Take an integer $M\ge\max(3,16F_n/(\kappa p))$. Every $J=L/p\ge M$ is a sum of packet sizes in $[M,2M-1]$. Choose $t_0$ small enough that each of these finitely many packet errors is at most $\kappa pm\tau/4$. Tensoring the normalized packets gives (2) with one choice of $t_0$ for all $J$. This construction can require very long packets and very small $t_0$ as $n$ increases.

### What a ground state must contain

With $A=16/(2-q)$, the all-zero, all-data trial already gives $E_0\le0$. For $\nu\ge0$, (1) implies that unrestricted ground states satisfy

$$
 \frac{\langle N_C\rangle}{L}\le 4(A+d_-g^2)\tau,\qquad
 \frac{\langle N_1^W\rangle}{L}\le (A+d_-g^2)\frac{h^2}{4U}.
$$

The packet upper bound gives the same estimates for a ground energy minimized within the packet's charge block. Choose $d_-g^2\le\kappa/4$ as well. Equations (1) and (2) then give

$$
 \frac{\langle N_{WWW}\rangle}{L}\ge\frac{(2-q)\kappa}{64}.
$$

Every vector supported on triple-free words lies at least $\kappa\tau L/4$ above the unrestricted ground energy in expectation. These are bulk energy-density comparisons. They hold for coherent marker motion and an arbitrarily entangled payload. A nonzero local triple density is compatible with a translation-invariant pure state. The inequalities do not resolve the energy of an isolated interface between two translates.
