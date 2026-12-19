# Linear number of ramps and the physical momentum

Use [the statement](README.md), [block costs](BLOCKS.md)
and [the matrix bound](ACTIVITY.md). The argument first works
on any interval $I$ of length $l\ge r$ divisible by $b$,
including the entire ring. Build the tree inside $I$. The matrix
estimates use the full $G$, so (5) of the matrix proof applies
to this root too.

## Exponential bound in operator norm

Put $D=D_w(z_*)$ for the distance of the root **output** to
a phase. One move changes $D$ by at most $2bs/l$. Since the
output is within $\eta/2$ of the raw vector,
$$
 D\ge 2\eta\ \Longrightarrow\ d_I\ge\eta/b\ge2\delta,\qquad
 d_I\ge 6\eta\ \Longrightarrow\ D\ge5\eta .
$$
Thus compression to $D\ge 2\eta$ costs at least $c/2$ by
the raw interval bound. Let $Q=1_{[0,c/4]}(G)$ and let $B$
be a sufficiently large constant with $B>4bs$. Start with
$f_0=1$ and use linear ramps $f_i$ of $D$ from zero to one
between $2\eta+2(i-1)B/l$ and $2\eta+(2i-1)B/l$, clipped.
Use $m=\lfloor\eta l/B\rfloor$ ramps, so $f_m=1$ above
$4\eta$. Work at lengths with $m\ge1$.

On unit vectors $v\in\operatorname{ran} Q$ take the suprema
$Z_i=\sup E(f_i v)$, $W_i=\sup\|f_i v\|^2$. Then
$Z_i\ge c W_i/2$ for $i\ge1$. Use
$$
 E(f_i v)=\operatorname{Re}\langle f_i v,f_i Gv\rangle
          -\tfrac12\langle v,[f_i,[f_i,G]]v\rangle .
$$
The first term is at most $(c/4)W_i$ since $Gv$ is in the
same spectral subspace. Every changed ramp has $f_{i-1}=1$
at both ends of its move, and the squared change is at most
$(2bs/B)^2$. Hence (5) of the matrix proof gives
$$
            Z_i\le Z_i/2+
               \tfrac12(2bs/B)^2 K_*(Z_{i-1}+W_{i-1}).
$$
Choose $B$ so $(2bs/B)^2 K_*(1+2/c)\le1/2$. Then $Z_i$ at
least halves beyond the first step and $W_i\le 2 Z_i/c$.
For the first step use $W_0=1$, $Z_0\le c/4$.
In particular $W_m+Z_m\le C_2 e^{-a_2 l}$. Taking square roots
proves the norm estimate, also on subintervals. Lengths below
$B/\eta$ are covered by the trivial probability bound with a
constant prefactor.

## Shifting the momentum

Now use $l=L$. Let $g_p$ be the indicator of whole-ring Hamming
distance at most $7\eta$ to phase $p$. Label phases so that
translation sends $p$ to $p+1$. Take
$$
     U_j=\sum_{p=0}^{b-1}e^{-2\pi i jp/b}g_p,\qquad
                 A=U_j^\dagger U_j=\sum_p g_p .
$$
The supports are pairwise separated by more than one move for
large $L$. On the range of $Q$ the squared norm loss of $U_j$ is
at most $W_m$. For unit vectors in $[0,u]$ with $u\le c/4$,
$$
 E(U_jv)=\sum_p E(g_pv)
 \le \operatorname{Re}\langle Av,Gv\rangle+
                       C_3(Z_m+L W_m)
 \le u+C_4 e^{-a_3 L}.                                          \tag{1}
$$
Indeed every move changing any $g_p$ has $d\ge6\eta$ at both
ends once $s/L<\eta$. Use the double commutator as above with
the original matrix bound on $f_m v$ and the full ring,
absorbing the factor $L$ by halving the exponent. The indicator
of the nearest phase is unambiguous near a $7\eta$ boundary.

In physical coordinates $U_j$ changes momentum by $2\pi j/b$
exactly if $G$ itself is the physical Hamiltonian. Apply (1)
on the whole subspace with initial momentum $P$ and energies
through $u$, divide by the uniform lower squared norm, and use
the variational principle. This proves (3) of the statement.

## A change of frame that need not commute with translation

Suppose $G=V G_{\rm phys} V^\dagger$ for a unitary circuit $V$
on the same sites, where $G_{\rm phys}$ commutes with physical
translation. Suppose each gate changes at most $s_0$ sites and
$$
            \sum_{\rm gates}\|V_i-1\|\le\eta L/(2e s_0)
$$
with $e=\exp(1)$. Let $\widehat g_p$ in the physical frame use
radius $9\eta$ for the same onsite indicators, and define
$\widehat U_j$ accordingly. These larger balls are still disjoint.
A product expansion of $V^\dagger$ in identity and gate differences
has to use at least $\eta L/s_0$ differences to send a vector
supported on $g_p$ outside $\widehat g_p$. Hence
$$
 \|(1-\widehat g_p)V^\dagger g_p\|
 \le e^{-\eta L/s_0}\prod_i(1+e\|V_i-1\|)
 \le e^{-\eta L/(2s_0)} .
$$
By (2) of the statement and the disjoint phases,
$V^\dagger U_j v$ differs from $\widehat U_j V^\dagger v$ by
exponentially little on the unit ball of the range of $Q$.
Indeed split with $1-A$ and the $b$ different $g_p$.
The same expansion with radii $6\eta,8\eta$ gives a
physical Hamming tail at $8\eta$.

Start now from $v=Vv_{\rm phys}$ where $v_{\rm phys}$ belongs to
the physical momentum and energy window under consideration.
Project $V^\dagger U_j v$ to momentum $P+2\pi j/b$.
The comparator $\widehat U_j v_{\rm phys}$ already has that
momentum, so projection loses exponentially little norm.
As $G_{\rm phys}\ge0$ and commutes with the projection,
it can only decrease the unnormalized energy in (1).
This proves the same variational inequality even for a
nonperiodic circuit. It avoids multiplying the norm error by
the largest physical energy.

All rates above allow inverse-polynomial dependence on
$1+C+1/c+c+b+s+r+s_0$, and all prefactors and size cutoffs
can be taken polynomial in those quantities. One can always
reduce $c$ to $\min(c,1)$ first. Analytic proof by Codex
(GPT-6), 2026-12-19. No independent review.
