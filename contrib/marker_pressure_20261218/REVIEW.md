# Review of the rooted thermal transfer

**[Proved]** Scope of [issue 4](https://github.com/jkudlerflam/cd-conjecture/issues/4).
The [physical pin proof](../thermal_ensemble_20261028/ensemble/PINNED_MARKER.md)
and [length-fugacity theorem](../thermal_ensemble_20261028/exact/LENGTH_FUGACITY.md)
have different hypotheses. Here is a check of the interface and of the
reference argument. The new [fixed-count estimate](README.md) and
[inversion](PRESSURE.md) also bypass several steps for the literal
finite-alphabet physical Hamiltonian.

## All words and pressure

The unconditional cut proof of the pin estimate uses two incident
bonds of norm at most $J$. Comparing the uncompressed and compressed
operators to their respective cut operators costs $2J$ in each
space. The cut traces are $d$ and $q$ times the same exterior trace.
Thus the factor $d/q$ and the signs of the two $4J$ bounds are correct.
This proof does not condition on a marker count. For the literal
rooted maps only movement of the distinguished marker is extra, with
the explicit operator bound in (2) of the new note. The pin proof
also works for non-translation-invariant bonds with a uniform norm,
whereas (1) in the new note uses translation.

The all-word dictionary retains the entire internal state at every
marker and bulk site. Length one, very long gaps, and consecutive
markers are included. The case $M=1$ uses a permutation of the word
when the marker moves, and $M=2$ has the two oriented boundaries.
Deleting **all** boundary interactions instead of just the distinguished
motion would require charging the other deleted terms as well.
None of these comparisons proves that an unbounded malformed-sector
readout can be treated as a bounded intercell interaction.
The [positive completion](../thermal_ensemble_20261028/ensemble/ILLEGAL_SECTORS.md)
changes the original microscopic rules on illegal strings. The
all-word pressure theorem covers either bond, while the completed
model's further onsite estimates belong to that model.

## Infinite cell space and the two limits

For the more general rooted theorem, keep $T>0$ fixed. In a trace-class
neighborhood the tilted on-cell heat trace is finite. At fixed cell
number the full interaction is a bounded perturbation, so min–max
on eigenvalues gives finite trace. Cutting a concatenation of two open
chains changes its log trace by at most $C_{\rm cut}/T$ relative to
the product, since the total length operator adds. Iterating on blocks
of size $k$ puts upper and lower rates within $C_{\rm cut}/k$ of the
block pressure. Thus the pressure exists. The positive length series
gives convexity, and increasing the penalty by $x>0$ lowers pressure
by at least $\ell_{\min}x$ because every length sector has
$L\ge M\ell_{\min}$. The interior sign hypothesis gives precisely
one zero.

The two orders of the double series over lengths and counts agree by
nonnegativity. Its abscissa in $s$ is the zero of the pressure per
marker by the sign of that pressure on either side. In fact at the
zero the log trace for $M$ cells is bounded in absolute value by
$C_{\rm cut}/T$ for the open convention, from the same block iteration,
so the series diverges there. The pressure per physical length is
this abscissa whenever the limit exists and the physical comparison
is subexponential in $L$. In the finite-dimensional physical problem
the limit follows by the cut estimate on physical intervals. In
particular no signed cyclic trace is needed.

For the selected lengths $b,b+1$ the actual fixed-length limit follows
also without a full-space identification. For two prescribed lengths
$L_1,L_2$ and a total of $K$ cells, distinct prefix counts giving
length $L_1$ define mutually orthogonal subspaces, by strict positivity
of every cell length. In an eigenbasis of each compression, Jensen
bounds its trace exponential by the corresponding diagonal sum of
the full exponential. Internal terms preserve both length constraints
if they commute with total length on their own supports. Removing the
crossing terms therefore bounds the compressed trace below by the
product times $e^{-C_{\rm cut}/T}$. Summing the orthogonal subspaces
and then $K$ proves supermultiplicativity after this constant factor.
All large lengths occur since $b,b+1$ are coprime, and the finite local
code and bounded interactions give an exponential upper bound.
The superadditive limit follows by decomposing a long length into
fixed-size blocks and an attainable remainder of bounded size.
This checks the prefix argument including its multiplicities.

## Tilted erasure and a one-point bound

Use the reference notation of LENGTH_FUGACITY §§3–4. In a specified
defect set, the unital extension of the code acts as the normalized
partial trace over erased factors. For a locally reducing $B_X$ the
difference from the extension kills the entire local code and costs
at most $2\|B_X\|$ on its complement. The length difference is
exactly $\sum_j Q_j(\ell_j-\bar\ell)$, since an erased cell is replaced
by its code mean length. Thus the lower comparison in that proof is
block diagonal in defect sets, even if the original reference moves
the defects. Within a fixed set the erased heat factors separate
from the remaining partial trace. Jensen on an eigenbasis of that
partial trace bounds its partition function by the code trace
divided by $d_P^{|S|}$. The binomial sum gives

$$
 0\le p_D(T,s)-p_P(T,s)
     \le \delta_T(s)=T\log(1+t_s(\beta)/d_P).
$$

This is a length-tilted assertion. The partial trace is not required
to preserve total physical length. The reference and its selected
code must be transferred back through their own pressure limits or
zeros. The factor $1/b$ in (17) there follows by using the **code**
minimum length on the interval with the uniform error.

If only the bound at $s_P(T)$ is available and the full reference
tilted trace exists on a neighborhood there, one still has

$$
 0\le s_D(T)-s_P(T)
      \le \delta_T(s_P(T))/\ell_{\min,D}.
$$

Indeed at $s_P$ the full pressure is in $[0,\delta_T(s_P)]$.
Trace convergence extends to larger $s$ because the lengths are
positive. The full pressure decreases at least at the rate
$\ell_{\min,D}$, proving the claim. Here the full minimum can be one.
This is sufficient to transfer any fixed thermal power when
$\delta_T(s_P)$ decays exponentially.

Finally, the original formula (9d) follows by bounding the motion of
the zero via its minimum slope, then applying the differentiability and
uniform expansion stipulated there. For a convex tilted pressure one
can also use just pointwise convergence near the limiting zero, its
nonzero limiting derivative, and the expansion **at that zero**:
the secant argument of [PRESSURE (7)](PRESSURE.md) applies directly
with the negative slope and reciprocal conversion factor.
All comparisons first pass to pressure at each fixed $T$, then
send $T$ to zero. A bounded seam error in total energy is generally
too large to determine a $1/L$ Casimir correction. A small fixed
pressure error alone also does not determine the quadratic thermal
term.
