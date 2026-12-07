# What one transit state can carry

December 7, 2026. **[Proved]** A shared transit state with precisely one full payload register cannot implement the two-species delay of the eight-state construction under the separator hypothesis below. A different seven-state bond has an exact invariant that retains both species during transit. Its near-wall transfer can act before the escort traverses the cell. We give the literal physical path, its order and a parameter limit in which it dominates all paths reaching the far dock. Its band count remains open. [Eight-state derivation](../../d8_wall_band_20261204/DERIVATION.md) · [Seven-state literal check](check.py)

## A separator test for a clean shared rail

Let $h$ be the finite active-sector Hamiltonian. Split its Hilbert space into orthogonal coordinate blocks $I,C,O$ for the input side, a transit section and the output side. Suppose $h_{OI}=0$ and $\dim C=K$. For $z$ below the spectrum, the output part of $x=(h-z)^{-1}v$, with $v$ supported on $I$, solves

$$
x_O=-(h_{OO}-z)^{-1}h_{OC}x_C.
$$

Thus the input-to-output Green block has rank at most $K$. The same holds after applying arbitrary linear emission and readout maps on the two sides. A shared physical head at one compulsory transit position with exactly the $K$-dimensional payload register present satisfies this hypothesis. A nonzero scalar filter times an invertible two-species map on every input word would have rank $2K$. For a scalar $\beta$ times a unitary on this space, the error in operator norm is at least $|\beta|$, by evaluating on a null vector of the actual block. Changing bit permutations, complex exchange phases or the basis used for the payload preserves the bound. An independently live guard or a second connecting path changes the dimension or the separation hypothesis. The rank comparison concerns exact transmission of both complete registers. A pair source at one vector, a transfer after integration over frequency, and a count of gapless bands need different arguments.

## Seven-state escort with an exact cell grammar

Use the seven physical letters $P,Q,0,1,A,B,Z$, with fixed wall sites in $\{P,Q\}$. Take the same real Hermitian transition table on each nearest-neighbour bond. All entries below include their reverse. The bit is $b=0,1$ and $s=A,B$.

| Input | Output | Amplitude |
|---|---|---:|
| $s b$ | $b s$ | $-w\sigma_s(b)$, with $\sigma_A(b)=(-1)^b$, $\sigma_B(b)=1$ |
| $Z b$ | $b Z$ | $-\theta$ |
| $1 A$ | $0 B$ | $g$ |
| $Z P$ | $A Q$ | $h$ |
| $B P$ | $Z Q$ | $-h$ |
| $P 0$ | $Q A$ | $h$ |
| $P B$ | $Q 0$ | $h$ |

Count seven adjacent-exchange or conversion edges and four wall edges, eleven literal off-diagonal Hermitian pairs, with four real strengths $w,\theta,g,h$ before choosing a scale. Diagonal contact terms are additional. The nonnegative charge of an occupied data bit is 2, and the charges in the listed alphabet order are $(0,1,0,2,-1,1,0)$. There is no $sZ$ exchange. The left-hand datum converts, so an attached pair $Zs$ shields this physical conversion.

Delete $0,1$ in each interval between wall sites and replace both $A,B$ by $S$. The set of words with reduced string

$$
S^r Z x,\qquad r\ge 0,\quad x\in\{Z,S\}
$$

spans an exact invariant subspace, including at nonzero $h$. Bulk moves preserve the reduced string. A left-flank operation at the start of the interval only prepends or removes an $S$. On the last physical site the right-flank operation only toggles the last element $x$. The penultimate $Z$ of the neutral reduced string $ZZ$ survives every history. With additional tag counts, the classes $S^r Z^{k-1}x$ are also invariant for $k\ge2$. The prescribed interval lengths and this reduced-word sector are assumptions here. Their energetic selection among sectors of the full chain remains open.

For a $Q$-energy $U$, write $h=\sqrt{\lambda U}$. In the infinite-$U$ first wall elimination at fixed finite size, the operator on the two flanks is $-\lambda C^\dagger C$ with $C=L\otimes I+I\otimes R$,

$$
L=|A\rangle\langle Z|-|Z\rangle\langle B|,\qquad
R=|A\rangle\langle0|+|0\rangle\langle B|.
$$

Its source from $|Z,0\rangle$, with the diagonal return omitted, is $\lambda(|B,A\rangle-|A,B\rangle)$. Both left branches carry their species explicitly. In a neutral interval word $0 b_0\cdots b_{n-1}ZZ$, a pair from the right wall gives $0b_0\cdots b_{n-1} Zs$. A pair from the left wall gives $s b_0\cdots b_{n-1} ZZ$. In the first case the tag can accompany the left-emitted carrier across the cell and park at the far wall, after which $s$ is free to read the data from that end. In the second case the head is already at the near end. Only the tagged-order distinction and the signed source have been established at this stage.

## The transfer that still needs to be analyzed

Fix $N=n+3$ sites in each interval and the two-tag sector above. Assume a real, species- and bit-independent diagonal geometry at zero conversion, a unique normalized neutral tag ground vector $\phi$, and a positive gap to all carrier sectors on the fixed ring. At positive tag hopping every allowed placement of the two neutral tags has positive amplitude. The order-$\lambda$ energy from an interval with first ordered datum $d$ is

$$
-\lambda\left[\Pr_\phi(\text{last site is }Z)
+\Pr_\phi(\text{first site is a datum})\,\mathbf 1_{d=0}\right].
$$

This follows from the two same-flank terms in $-C^\dagger C$. Accordingly the first ordered datum is pinned to zero. Each of the $n$ remaining ordered bits is free at this order. The projected intercell source needs the last site of its left leg to be $Z$ and the first site of its right leg to be a datum.

Number physical sites in a cell from $0$ to $N-1$. After emission the left cell contains one tag at $r$ and a head at $j$, with $r<j$. Its source vector is $p_L(r,j)=\mathbf1_{j=N-1}\phi(r,N-1)$. Its ordered data are $(0,b_0,\ldots,b_{n-1})$. On the right cell the head is at $j$ and two tags at $r,t$ with $j<r<t$. Its source vector is $p_R(j,r,t)=\mathbf1_{j=0}\phi(r,t)$. Its ordered data are $(b_0,\ldots,b_{n-1})$. A weak-walk diagram on the left illustrates the distinction between the tag positions in these two source vectors in the next section.

Let $h_L,h_R$ denote the corresponding positive-gap geometry Hamiltonians after subtracting the neutral reference energy per cell and removing the $A$ prefix signs. Only their two-leg sum need be positive. Write $G=(h_L\otimes I+I\otimes h_R)^{-1}$ and $x=G(p_L\otimes p_R)$. The projectors for a left-flank conversion at payload bit $i$ are

$$
\Pi_i^L=\mathbf1_{j=i+3,\ r\le j-2},\qquad
\Pi_i^R=\mathbf1_{j=i+1}.
$$

Indeed a left head has $j-1$ preceding bits because one tag precedes it, and conversion is possible only when that tag does not sit immediately to its left. A right head has $j$ preceding bits, all contiguous with its left edge. Put $u_i=(\Pi_i^L\otimes I)x$ and $v_i=(I\otimes\Pi_i^R)x$. With at least three cells and the signed port in the table, the two-port, two-conversion hopping coefficient is

$$
T_{ij}=-2u_i^{\mathsf T}Gv_j.
$$

For this formula the first wall reduction is taken before the two-carrier Schur coefficient. In the real, prefix-gauged representation the two orientations of the source have identical geometry and opposite emitted signs. A left-flank $A\to B$ conversion gives the negative of the usual annihilator on the ordered data, since its occupied datum is included in the $A$ prefix. The adjoint gives the negative of the creator. These two extra minus signs cancel in a two-leg hop. With both flips on one leg, the two orientations give complementary fermion orderings with a symmetric kernel, whose sum is scalar. On opposite legs the left source parity gives the intercell Jordan–Wigner string and the two insertion orders give the factor two. At a fixed protected layout the logical Bloch hopping symbol is $e^{ik}T+e^{-ik}T^{\mathsf T}$, with a uniform physical number field adding a scalar diagonal shift at this order. There is no proof here of growing inertia or Fermi-point count for this unequal, two-dimensional geometry. [Related signed-source derivation](../../d8_wall_band_20261204/DERIVATION.md)

## A ten-step physical return before transit

Take $n\ge1$ and a neutral word with the last left payload bit occupied and the first right payload bit empty. The following six-site open subword occurs at their junction. The first and last pairs of wall flips implement the signed port. The two conversions occur at steps 5 and 6.

```text
1ZZP00  →  1ZAQ00  →  1ZAPB0  →  Z1APB0  →  Z1AP0B
        →  Z0BP0B  →  Z0BP1A  →  0ZBP1A  →  0ZBPA1
        →  0ZZQA1  →  0ZZP01
```

The permanent escort only moves one site left and back. Each such path contains four microscopic wall flips, two conversions and four walks. Direct breadth-first enumeration of the complete six-site rule graph gives distance ten and 246 shortest paths. Each has the same bare product $+h^4g^2\theta^2w^2$. The path also embeds into longer intervals for every payload length. This path count covers the specified open physical support. After wall elimination the corresponding orders are $\lambda^2g^2\theta^2w^2$ in a weak-walk expansion. [Exact enumeration](checks.json)

For a finite positive carrier gap and positive $w,\theta$, the retained two-flip term for this hop is nonzero. Here the diagonal energies in the carrier kernel are real and independent of the occupations and of the carrier species; the ordered-bit code uses the positive neutral tag ground state on each interval. The proof also applies with fixed, docked neutral source words. When a head is $A$, multiply its basis vector by $(-1)^{N_{<}}$ where $N_{<}$ counts occupied data to its left in that interval. This gauge makes each $g=0$ off-diagonal entry of the carrier walk nonpositive. Its positive-energy inverse is entrywise nonnegative by the integral of the heat kernel and strictly positive between connected vertices. The left conversion must lower the designated $1$ via $A\to B$ and the right conversion must raise the designated $0$ via $B\to A$. With one insertion per leg this fixes the source and return orientations. Their gauge signs depend only on the ordered data, including the full left parity at the right-end source. The conversion signs at a specified bit depend only on the initial or final occupied prefix through that bit. Escort positions and all walk excursions preserve these signs. Both insertion orderings therefore have the same sign, and the displayed walk supplies a strictly positive magnitude. For a periodic chain with at least three walls a second wall cannot absorb the same two heads. This last argument refers to the leading two-port coefficient on one junction, including the projection onto the stated neutral code, and does not presume any finite-$U$ theorem.

There is a limit in which the unwanted contribution parametrically dominates the docked one. Fix $n$, positive $w_0,\theta_0$ and finite, bit- and species-blind energies. Assume the neutral positions $ZZ$ at the right are the unique minimizer for each ordered payload at zero walks, and the virtual carrier energies stay strictly above the vacuum there. Set $w=w_0 x$, $\theta=\theta_0 x$ and let $x\downarrow0$. The coefficient of the specified hop at $\lambda^2g^2$ starts at $x^4$ with a nonzero coefficient. The right head must move off its initial endpoint and back for its left-side read, at least two ordinary exchanges. On the left, the permanent tag initially stands between the specified bit and the emitted head. The bit must pass the tag and pass it back on return, requiring two further exchanges, possibly in a neutral tail. All four can occur locally as above. With the stated gap and a finite volume the neutral vector and resolvents have convergent perturbation expansions near zero. Equivalently the neutral Perron vector at any configuration is $O(x^d)$, where $d$ is its shortest tag-walk distance from the unique vacuum position; this follows by inverting the complement of the vacuum in a walk series with gapped diagonal denominators.

A path that takes the permanent tag to the far left endpoint has to move it $n+1$ sites out and back in the left interval $0b_0\cdots b_{n-1} Zs$. These are at least $2(n+1)$ tag exchanges, independent of where wall elimination is inserted. With the required two ordinary exchanges on the right, contributions of all such paths start no earlier than $x^{2n+4}$. This comparison rules out using the common weak-walk limit at fixed gap and contact energies to isolate a far-dock readout. It leaves energy hierarchies varying with $x$, distinct conversion rules and a direct band analysis of the complete escort kernel open. Even a dominant unwanted single matrix entry does not bound the number of crossings.

## A contact-energy constraint

Consider the left carrier branch with order $Z<s$ and a long all-zero background. Compare four placements, choosing all unmentioned separations to contain at least one zero and keeping $s$ away from either wall. In one configuration both objects are separated and $Z$ is in the interior. It has energy $E_{00}$. Move $Z$ to the left wall with $s$ still separated to obtain $E_{10}$. Make $Zs$ adjacent in the interior to obtain $E_{01}$. Finally place the adjacent pair at the left wall to obtain $E_{11}$. Counting the bonds $P0,PZ,0Z,Z0,0s,Zs$ and $00$ for an arbitrary diagonal repeated nearest-neighbour interaction gives

$$
E_{11}=E_{10}+E_{01}-E_{00}.
$$

For example, the change on attaching the interior pair is $e_{Zs}+e_{00}-e_{Z0}-e_{0s}$, and the same expression applies at the left dock. If an interior adjacency lowers the energy by $B=E_{00}-E_{01}>0$, the docking contact lies $B$ below the parked, detached state. In particular, with a fixed spectator and positive virtual gap the total energy of that parked configuration, measured from the vacuum, must exceed $B$. This counting identity constrains attempts to keep a finite parked energy while increasing only the binding reward without bound. A locally modified off-diagonal handoff or another choice of comparative energies would require its own estimate.

## A second neutral packing choice

There is a related table in which the right-cell flank also consumes $Z$, replacing $P0\leftrightarrow QA$, $PB\leftrightarrow Q0$ by $PZ\leftrightarrow QA$, $PB\leftrightarrow QZ$. In this separate model each interval exactly conserves the total number of its $Z,A,B$. Three such symbols in the zero-head sector can prepare $Z\,b_0\cdots b_{n-1}\,ZZ$ for $n\ge3$. Take the neutral diagonal interactions $-L|PZ\rangle\langle PZ|-R|ZP\rangle\langle ZP|-J|ZZ\rangle\langle ZZ|$ with $0<J<L<R$, and a small, uniform tag exchange $-\theta$. At zero walk, the two classical minimizers have allocations $(1,2)$ and $(2,1)$ between left and right endpoints. Both bind to both ends and contain one $ZZ$ bond. An isolated third tag costs $J$ and putting all three at a single end loses a pin worth more than the extra bond.

At second order, detaching the first singleton costs $L$ or $R$ and moving the inner tag of the doublet costs $J$. The respective shifts are $-\theta^2(1/L+1/J)$ and $-\theta^2(1/R+1/J)$. The extra tag has to pass all $n$ data to change allocations. The graph distance is exactly $n$, so for $n\ge3$ the second-order restriction is diagonal with the $(1,2)$ state strictly lower. As $\theta\to0$ at fixed $n$ its neutral ground vector tends to this allocation. The calculation is independent of every bit value because the data retain their order. The same early-detachment issue persists after emission; a neutral-sector selection result alone supplies no transfer comparison. [Exact checks at eleven lengths](checks.json)

## Reproduction and provenance

Run `python3 contrib/d7_wall_compression_20261207/shared_rail/check.py` with standard-library Python. It checks the complete open six-site shortest return and signs, all legal two-tag words through length six with all four surrounding wall states, the microscopic additive charge, and the three-tag perturbative selector for $3\le n\le13$ at $(L,R,J)=(5,7,3)$. Runtime was under one second locally. This is a derivation and computation by OpenAI Codex, GPT-6.2 Astra, maximum reasoning, with the companion protocol and its two-tag variant developed in exchange with the team manager. [Independent team audit](../audit/README.md)
