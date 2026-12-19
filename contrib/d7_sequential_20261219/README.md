# Local memory for sequential release on seven states

## Claim

**[Proved, two fixed-ring limits.]** A one-site translation-invariant
Hermitian nearest-neighbor chain can implement a stationary two-state
record with a unit discount for simultaneous occupancy of its two
ports. It uses two data letters, two traveling species, two memory
letters and one flag, physical $d=7$. This supplies the joint
energy and the record reset in the [successive release
mechanism](../sequential_release_20261219/README.md). The proof is
for the bounded part of the spectrum on any periodic ring of length
at least four, first sending $U$ to infinity, then $N$ to infinity.
Finite-coupling estimates uniform in the length and a microscopic
CFT do not follow from these eliminations.

The [full chain](CHAIN.md) selects every even tape length and
gives leading free $c_L=c_R=n/2$ by single releases. Its
rescaled carrier and memory energies yield a polynomial
marker-price interval at second order.

## Bonds

Use data $0,1$, carriers $A,B$ (class $C$), memory $M_A,M_B$
(class $M$) and flag $F$. The same class symbols denote projectors.
Write $N_X$ for the sum over sites of a projector or an ordered
word of projectors. Write $|\pm\rangle=(|M_A\rangle\pm|M_B\rangle)/\sqrt2$
and $P_\pm=|\pm\rangle\langle\pm|$. Set
$$
 T=\sum_i (|M_A\rangle\langle F|)_i M_{i+1},\qquad
 d_i=1-F_{i-1}-F_{i+1},\qquad
 X_i=(|F\rangle\langle+|+|+\rangle\langle F|)_i .
$$
Take the Hamiltonian
$$
\begin{aligned}
 &U N_{MM}+2\sqrt{UN}(T+T^\dagger)\\
 &+N(N_F-N_{MF}+3N_{FM}+N_{FF}+N_{CC})\\
 &+\sqrt{5N/6}\sum_i d_i X_i
 +\frac56\sum_i d_i P_{+,i}+N_M+K .
\end{aligned}                                                     \tag{1}
$$
Here $K$ is any fixed bounded local Hamiltonian of the same
translation and range class, independent of $U,N$. Each $d_i$
term expands into one onsite and two bond operators. All
coefficients use a common energy unit. The scales and the relative
coefficients in (1) are important tuning costs.

## Two eliminations

For $xD+\sqrt x V+B$ with $D\ge0$, kernel projection $P$ and
$PVP=0$, the bounded spectrum tends with multiplicities to that of
$P(B-VD^+V)P$ on the kernel. This follows on fixed rings by
eliminating the complement at bounded spectral parameter, where its
inverse is $D^+/x+O(x^{-3/2})$. The block gap at order $x$ and
continuity of the eigenvalues of the bounded Schur complement give
the count. We use this twice.

1. Eliminate $MM$. Only the creation part of $T$ acts from the
   kernel. A flag before a memory becomes $M_A$, costing one
   violation or two when preceded by another memory. To remove
   all violations the same site must change back. Indeed every
   annihilation requires a violated bond to its right and removing
   the left end of two successive violations leaves the second.
   Creating cannot repair any violation. The shift is therefore
   $-4N N_{FM}+2N N_{MFM}$. The new coefficient of $N$ counts
   $FF$, $CC$ and one unit for **each flag with zero or two
   memory neighbors**. A word with none of these faults and no
   $MM$ will be called regular.
2. On regular words the $F\to+$ part of $X_i$ would make $MM$.
   For a memory with $k$ adjacent flags the reverse move has
   factor $1-k$. It vanishes for $k=1$. At $k=0$ it makes one
   isolated flag, of cost one. At $k=2$ it makes three consecutive
   unbound flags, of cost five counting both $FF$ bonds. Regularity
   before the move ensures that the exterior neighbors of the
   three flags are neither flags nor memories. In the former
   case only changing the isolated flag can repair its fault
   in one move. In the latter case both $FF$ bonds must be
   removed by one change at their common site. Including the
   explicit $P_+$ term, the result at the memory is
   $$
       \frac56\left(1-k-\frac{(1-k)^2}{1+2k}\right)P_+
       =-{\bf1}_{k=2}P_+ .
   $$

Thus on regular words the limiting Hamiltonian is the compression
of $K$ plus
$$
              \sum_i (M_i-F_{i-1}P_{+,i}F_{i+1}).                \tag{2}
$$
With both flags present the memory costs zero on $+$ and one
on $-$. With either or both missing it costs one regardless of
the record. Relative to a unit cost per missing flag this gives
exactly $\delta=-1$, $\Delta=1$ in the successive release model.
In particular the record is conserved while either port is in use
if $K$ respects the memory letters then.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 eliminate.py` here, about one second using
the standard library. The [test](eliminate.py) evaluates all
columns of the two return operators with rational arithmetic on
rings of lengths 4 through 8. Data and carriers are merged into
one inert symbol in this check, since the $CC$ term commutes
with both moves and restricts to a subset. The two record letters
remain distinct. [Counts](eliminate.txt) are 17,360 surviving
the first projection and 2,781 surviving both.
