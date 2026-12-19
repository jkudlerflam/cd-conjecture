# The single-hole fourth-order coefficient

**[Proved.]** Use [the physical chain](HOLE_SPIN.md)
at $u\ge139/200$, $\mu=4u-14/3-2z$ in a bounded
neighbourhood of the packing edge. In the retained
polynomial (24) subtract the perfect alternating value,
and gauge the nearest effective hop to $-u$. Write
$\widehat C=C+Lu^2/2$ for the scaled fourth-order
correction. Its **count-preserving** one-hole row sum
in the bulk is
$$
           d(u,z)=u^2/2+2u/3-2/3+4z/9 .                          \tag{45}
$$
The whole form, also for superpositions of counts,
satisfies with the notation of [(43)](HOLE_SPIN.md)
$$
 \left|\langle\widehat C\rangle-d(u,z)k\right|
           \le C_0\left(d+1+\sqrt{(k+1)(d+1)}\right).             \tag{46}
$$
Here $k$ is mean hole count and the unsubscripted $d$
on the right is the mean of the positive shifted hole
form. The number-changing operator **one order earlier**
has a separate second-order effect on the edge. Equation
(45) alone does not determine the shift.

## Direct calculation on a single wall

Work before the final gauge. Use a sufficiently large odd
ring with maximal particle count $N=(L-1)/2$. There is
one empty bond $p,p+1$ and the word alternates elsewhere.
Write $A_p$ for it. Its legal single hops move the defect
by two sites, one lattice unit in squeezed coordinates.
Use bulk coefficients $\psi_{p+2r}/\psi_p=i^r$. This is
the negative-hop gauge at zero hole momentum, since
moving the defect two sites right moves a particle one
site left. The ratio is needed only for local rows, with
no phase condition around the odd ring. The physical
operators and all their finite-order local conjugations
are defined there before the gauge. These same rows
occur far from any boundary in every perfect alternating
continuation with one local defect.

Use $P$ for the blockade and $R$ for the inverse penalty
off $P$, zero on $P$. Let $a=-(\mu+6)/2$ be the diagonal
one-particle coefficient of $W$. The unscaled second
coefficient $K_2=P(W-TRT)P$ has row sum
$e_2=aN-u-1/3$. Indeed $T A_p=V_p$ fills the unique
$00$ to make four consecutive particles, so
$R V_p=V_p/3$. Only the middle deletion in those four
returns to $P$.

In the unscaled fourth coefficient the required row sum
before the packed subtraction is that of
$$
 -Z^\dagger R Z + P T R (W-e_2) R T P,\qquad
                       Z=(W-TRT)P.                             \tag{47}
$$
To verify equivalence to the local rotation, expand the
Schur complement at zero. The fourth term there is (47)
without $-e_2$. For the unitary sending the rotated space
back to physical coordinates its $P,P$ block is
$I-\epsilon^2 P T R^2 T P/2+O_L(\epsilon^3)$, by the
first generator and off-block second generator. The
complement residual of the physical operator on these
columns is $O_L(\epsilon^3)$ after projecting the output
off $P$, since the rotated operator starts in $P$ at
degree two and the unitary is identity to order zero.
Thus completing the square at zero costs only degree
six or higher. The two factors of the $P,P$ block give
the negative half anticommutator with $K_2$. On our
columns $P T R^2 T P=I/9$ with no other output, yielding
the stated $-e_2$ correction.

There is no hop from $V_p$ to another $V_q$.
Consequently the second term of (47) gives
$(2a+u+1/3)/9$. For the first term all nonzero off-block
images have penalty one:
* The hop has $L-3$ blocked images of modulus $u/2$.
  The two allowed ones were removed by $R$. Distinct
  input defects can share a blocked hop image only
  for defects four sites apart. In fact after two hops
  the alternating words must differ by two successive
  shifts, since a single shift changes the parity of the
  sum of positions locally. In the wrong order the two
  shifts give one blocked intermediate, with pattern
  $001100$. Both incident hops contribute coherently
  under the displayed phases. Counting both neighbours
  adds $u^2/2$ to the row sum of the squared norm.
* The two outer pair deletions from $V_p$ have amplitude
  $-1/3$ in $Z$. Each gives a triple of zeros next to
  a double occupation $11$, with the two possible
  orientations. Each such word is also obtained from
  one neighbouring defect $A_{p\pm2}$ by a hop. For
  example removing the first pair leaves a hop from
  $A_{p-2}$ with relative amplitude $(iu/2)(-i)=u/2$.
  The two orientations together add $2/9-2u/3$,
  including both cross terms.

This gives $(L-1)u^2/4+2/9-2u/3$ for the positive
$Z^\dagger R Z$ row. Double (47) and add $Lu^2/2$
as in the scaled subtraction. This proves (45).
## From a local row to a form estimate

The following observation applies also to other local
coefficients. Suppose a bounded finite-range sum on
allowed words has zero subtracted column from either
perfect alternating input, after grouping terms at changed
sites. Assume that its count-preserving rules are homogeneous
in physical space and its count changes are even. For
diagonal terms subtract a telescoping multiple of
$n_i^{\rm part}-n_{i+1}^{\rm part}$ to make the local
value zero on both perfect configurations, since their
two residual values sum to zero. This costs only a
bounded end term and does not affect an odd-ring row.
Then the expectation is the isolated count-preserving
row sum times $k$, up to the right side of (46), with
a constant depending on the local ranges and norms.

Indeed:
1. Entries with two nearby holes at one end and at least
   one at the other cost at most $C\sqrt{(k+1)(d+1)}$
   by the [two-hole estimate](HOLE_SPIN.md#smallness-of-the-number-changing-column)
   and Cauchy-Schwarz. This includes every change of
   particle count, since two particles change the local
   empty-bond count by four, and the denser side needs
   a defect by the zero-column hypothesis.
2. Around an isolated hole the remaining entries are
   precisely the one-wall diagonal and bounded shifts of
   that hole. Indeed the unchanged alternating exterior
   fixes the two phases. With one $00$ between them
   its location fixes all the interior letters. The
   only other possible locations differ by even steps,
   each two-site step moving the hole one squeezed site.
   Choose the isolation collar several times the term
   range so the whole move has free access. Conditions
   on a second hole within any enlarged fixed collar
   have the same bound as in step 1.
3. For each shift replace the output amplitude by the
   input amplitude. The norm of the differences squared,
   summed over configurations and tagged isolated holes,
   is at most $C d$ by telescoping the bounded number
   of nearest moves in $D$. Thus the replacement costs
   $O(\sqrt{(k+1)(d+1)})$. Counting all holes instead of
   isolated ones costs $O(d+1)$ by the same nearby-pair
   estimate. A bounded number of end terms can always
   be discarded.

For $\widehat C$ the hypotheses follow from
[the packed-column cancellation](PACKED_CANCEL.md).
The count-preserving terms remain homogeneous after
the phase change since the extra phases depend on net
displacement. This proves (46).

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 hole_shift.py` with
NumPy and SciPy in under a second. The [finite comparison](hole_shift.py)
forms (47) from the full physical matrices at lengths
9, 11 and 13 and $u=0.7,1,2$, $z=0$. It tests only
the local rows, without imposing a global twisted
eigenvector. [Output](hole_shift.txt). Codex GPT-6,
2026-12-19. No independent review.
