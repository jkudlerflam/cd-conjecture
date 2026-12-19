# Rotation tests independent of the neutral product fit

**[Proved conditional identities and finite-data optimization.
Numerical observations.]** Use the [same qubit, windows and
pair quadratures](README.md) and all measured full moments,
again setting symmetry-odd entries to zero. Here the error
metric is the largest individual relative change in the
specified **raw** entries. Give every entry its own correction,
retaining a common calibration $t>0$. No spatial reflection
constraint, statistical error model or state representability
condition is imposed on the corrected data.

## Rotations of even tensors

Test first the two- and four-point tensors for invariance
under $V\mapsto iV$, with $V=B+i\sqrt t K$. This hypothesis
on the separated even moments permits a test without
Gaussian factorization. It would follow from a common
angle with vanishing second harmonic, independent of
all other variables, since the only total charges are
$0,\pm2,\pm4$. It is preserved by identical linear filtering
of the two components with the same calibration at all
sites. The rotation acts on the **pair** quadratures.
There is no assumption of an exact microscopic spin rotation
on the open chain. In particular the nonzero first moments
are left out of this test.

Use $u,v$ for the two pair diagonals, $A,C$ for four $B$
and four $K$, and $M_{ij}$ for $K$ at positions $i,j$
and $B$ at the remaining $k,l$. A quarter turn after
normalization exchanges the components with one sign,
giving exactly
$$
             u=t v,\qquad A=t^2 C,\qquad M_{ij}=M_{kl}.
$$
The last identity requires no calibration. To impose all
rotations also, the only remaining charge to exclude is
four and its negative. The extra real equation is
$A-t\sum_{i<j}M_{ij}+t^2 C=0$, equivalent to
$$
         A/t=t C=M_{01}+M_{02}+M_{03}.
$$
These are necessary and sufficient tensor conditions
with odd-$K$ components zero. They say nothing directly
about the coefficient of a locking term in a Hamiltonian.

To fit within $\epsilon<1$, give each measured $x$ its
interval $x\pm\epsilon|x|$. All measured $u,v,A,C$ are
positive. Their intervals give bounds on $t$ and $t^2$
by taking the smallest and largest ratios. For each
opposite pair intersect its two intervals. An empty
intersection rejects the fit. Otherwise the interval sum
of the three intersections is $[s,r]$. For full rotations
it must intersect both the $A/t$ and $tC$ intervals
simultaneously. Three intervals intersect exactly when
they intersect pairwise. With $a=1-\epsilon,\ b=1+\epsilon$
this additionally requires $r>0$,
$$
           A a/r\le t\le r/(C a),\qquad
           s/(C b)\le t\le A b/s\quad\text{if }s>0
$$
where only the second pair of bounds is conditional on
$s>0$. Any sum in the intersection can be distributed
over the three opposite pairs. Different four-point
placements have independent entries, and shared two-point
data need only obey the same $t$. This proves exact
feasibility by intervals on $t^2$ and rational bisection
in $\epsilon$.

## Nonzero means and the Gaussian phase

A different test retains the one-point functions. In
the [common-phase Gaussian model](README.md#conditional-identities)
write $m_i=a_i e^{-\operatorname{Var}\Phi_i/2}$,
$\rho_j=\langle\cos(j\Psi)\rangle$ and $C_{ij}$ for
the phase covariance. The measured means
$\mu_i=\langle B_i\rangle=\rho_1 m_i$ are nonzero.
Then
$$
 u_{ij}\pm t v_{ij}=
 \begin{cases}
       m_i m_j e^{C_{ij}} &(+),\\
       \rho_2 m_i m_j e^{-C_{ij}} &(-).
 \end{cases}
$$
Consequently
$$
       u_{ij}^2-t^2 v_{ij}^2=\kappa\mu_i^2\mu_j^2,\qquad
                      \kappa=\rho_2/\rho_1^4 .                  \tag{4}
$$
This tests the *point* identification. Averaging over
different covariances can violate (4). We allow any
real $\kappa$ and do not test positive semidefiniteness
of a joint covariance.

For each pair put $U=u^2/(\mu_i\mu_j)^2$ and
$W=v^2/(\mu_i\mu_j)^2$. With fixed means the possible
left sides of (4), normalized by the mean product
squared, give intervals
$$
                 [a^2 U-b^2 t^2 W,\ b^2 U-a^2 t^2 W].
$$
With relative errors allowed on the means as well,
relax the squared mean products to vary independently
by factors in $[a^4,b^4]$. For $\kappa\ge0$ divide
the lower bound by $b^4$ and the upper by $a^4$.
For $\kappa\le0$ reverse the divisors. Include the
sign bound on $\kappa$ in each case. Requiring every
lower line below every upper line eliminates $\kappa$
and leaves rational bounds on $t^2$. The fixed-mean
minimum gives an upper bound for fitting (4) with
shared varying means and the independent relaxation
gives a lower bound. Neither is a sufficiency claim
for the full Gaussian hypothesis.

## Results

All entries are percentages. For these data the minimum
for full rotations agrees with the quarter-turn minimum
within $10^{-7}$ percentage points. The second column
is the maximum calibration-free discrepancy
$|M_{ij}-M_{kl}|/(|M_{ij}|+|M_{kl}|)$. The last two
columns are the relaxed and fixed-mean thresholds for
(4), without imposing rotations.

| State, placements | Opposite pairs | Even rotations | Relaxed means | Fixed means |
|---|---:|---:|---:|---:|
| Even 128, 0000 | 6.6655 | 6.6655 | .3900 | .3916 |
| Even 256, 0000 | 1.7724 | 2.3334 | 1.6859 | 1.7299 |
| Odd 256, 0000 | .5183 | 1.8342 | 1.3178 | 1.3326 |
| Even 256, all 16 | 8.0144 | 8.0144 | 2.6717 | 2.7300 |
| Odd 256, all 16 | 4.4068 | 4.4068 | 2.1462 | 2.2174 |

At both 256 parities the worst opposite pair is at 1111,
outer windows versus inner windows. The two even values
are $2.0654\,10^{-7}$ and $1.7589\,10^{-7}$. The odd
values are $2.5635\,10^{-7}$ and $2.3471\,10^{-7}$.
The matched 0000 even rotation test improves with length,
while the same placement of (4) with nonzero means
requires larger errors. The means can be boundary
sensitive. Neither comparison is an extrapolation.

Codex GPT-6, 2026-12-19. No independent review.
With Python 3.11 and NumPy, run the following here in
about two seconds. Both scripts include synthetic interval
checks. [Rotation code](quarter.py), [output](quarter.txt),
[nonneutral code](nonneutral.py), [output](nonneutral.txt).

```bash
python3 quarter.py even128.csv even256.csv odd256.csv
python3 nonneutral.py even128.csv even256.csv odd256.csv
```
