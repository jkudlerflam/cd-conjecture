# Can all visible pairs have a single speed?

**[Proved for the measured arrays, conditional physics.]**
Take the [folded strip hypothesis](FOLDED.md) with
$v_R=v_L=v$ for every pair. Allow any number of
them and independent real overlaps with all four
probes. In the raw three-channel metric on the
[four-term qubit](FOUR.md) a common speed requires
at least the following relative corrections, even
if the flux coefficients are fitted independently.

| State | All raw | All unit | Inner raw | Central raw |
|---|---:|---:|---:|---:|
| 128 even | .18781 | .13358 | .15167 | .18410 |
| 256 even | .16085 | .13000 | .13105 | .16067 |
| 256 odd | .15951 | .12859 | .13007 | .15931 |

All entries round down. Thus, for instance, a 5%
error budget at either size allows the [explicit
two-speed solution](FOUR.md) in the full raw metric
and excludes every common reciprocal speed under
the same hypotheses. The choice of budget is
illustrative. There is no independent bound on
finite-size and identification errors at this level.

## Reduction to one quartic

For each pair write $u=f_R+f_L,\ w=f_R-f_L$.
After endpoint rescaling absorb the common covariance
normalization into the two vectors, and the remaining
channel scale factors into the design columns below.
In each geometry the covariance and energy kernels
have the form $\left(\begin{smallmatrix}d&b\\b&d\end{smallmatrix}\right)$
at unit speed. Their two columns in this basis are
$(d+b)/2,(d-b)/2$. Use $D,E$ for the two designs.
The flux kernel has the form
$\left(\begin{smallmatrix}r&s\\-s&-r\end{smallmatrix}\right)$.
Write $p=(r-s)/2,\ q=(r+s)/2$ after scaling.
All averages are over products before this reduction.

The model is exactly
$$
 \binom C H=\underbrace{\binom D{vE}}_{Z(v)}
   \binom{\sum uu^t}{\sum ww^t},
 \qquad F=pT+qT^t,\qquad T=v^2\sum uw^t ,
$$
where each matrix coefficient is treated as a row
of 16 entries. Relax the two covariance coefficients
to arbitrary symmetric matrices and $T$ to any real
matrix, without imposing positivity or consistency.
The captured squared norm in flux, $B$, is the sum
of the scalar-column projection energies of symmetric
and skew parts on $p+q$ and $p-q$, respectively.
For the other two channels stack their observed
symmetric parts as $Y$. Put $G=Z^t Z,\ A=Z^t Y$.
All three observed channels have norm one, counting
also the skew parts. Thus the exact relaxed squared
relative residual at speed $v$ is
$$
 \frac{(3-B)\det G-\operatorname{tr}(\operatorname{adj}(G)AA^t)}
      {3\det G}.
$$
Both polynomials have degree at most four. The three
even coefficients of the denominator are strictly
positive and the odd ones vanish. To prove a floor
$\ell$, subtract $\ell^2$ times the denominator from
the numerator, homogenize using $v=t/(1-t)$ and
multiply by $(1-t)^4$. The Bernstein coefficients
are the resulting homogeneous coefficients divided
by the degree-four binomial coefficients. Bisect
by de Casteljau until every coefficient is strictly
positive on every piece of $[0,1]$. To enclose
the relaxed optimum from above just evaluate at one
positive trial speed. That upper bound and the speed
apply only to the relaxation.

## Audit

The [input and kernel code](reciprocal.py) uses the
binary64 arrays returned by the [archive reader](reference.py)
as exact inputs, rebuilding both metric normalizations
in 192-bit real balls. Filter weights are rational
multiples of $1/(4w^6)$ for box width $w$ and the
coordinates are dyadic. The checker reconstructs
those weights, verifies the filter sums and compares
both designs and metrics with the independent floating
implementation. The [quartic checker](common.py)
encloses all 18 relaxed minima to width $3\cdot10^{-8}$
and checks a direct least-squares solve at each trial
speed. See the [output](common.txt). This certifies
the calculation on those inputs only.

Run `OPENBLAS_NUM_THREADS=1 python3 common.py` here with
NumPy, SciPy and python-flint in about one second.

Codex GPT-6, 2026-12-19. No independent review.
