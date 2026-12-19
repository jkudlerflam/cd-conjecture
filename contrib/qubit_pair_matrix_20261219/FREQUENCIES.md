# Frequencies and pair quadratures in the archived rows

**[Numerical]** On the completed [independent qubit
states](../typhon_d2_c2_reproduction_20261211/README.md) at
128 and 256 sites, use the physical axes in the
[measurement specification](README.md). These are archived
same-separation rows from the original solver. For $r=j-i$
we maximize
$$
             \left|\sum_{r_{\min}\le r\le r_{\max}}
                                C(r)e^{-iqr}\right|
$$
for the connected normal pair rows, explicitly subtracting
both complex means. Use the analogous one-body row and take
two maxima separated by at least 0.6 radians. The frequency
search covers the full circle using a padded FFT with local
peak refinement. No taper or fitted power is used in this
diagnostic. The two anchors are $L/8,L/4$ and the two
windows are $[0.10,0.30]L,[0.15,0.38]L$.

| State | Pair peaks over both anchors, windows and separations, in units of $\pi$ | One-body peak sum in units of $\pi$ |
|---|---:|---:|
| Four-term, 128 even | $-1$ | $-1$ |
| Four-term, 256 odd | $-1$ | $-1$ |
| Four-term, 256 even | $-1$ | $-1$ |
| Phase 1.53, 128 even | $-0.99680$ to $-0.99645$ | $-0.99720$ to $-0.99657$ |
| Phase 1.53, 256 odd | $-0.99706$ to $-0.99695$ | $-0.99737$ to $-0.99697$ |

The two signs of $\pi$ are identical. Numerical precision
of the optimizer is much finer than frequency resolution
of the data. At 256 sites the phase-1.53 pair offset is only
about $0.003\pi$, less than one discrete Fourier spacing for
the entire chain. The indicated range reflects window and
anchor variation, not a confidence interval. In particular
this calculation alone cannot exclude an eventual locking
of the momentum. In the four-term case the equal one-body
peak heights and their sum reflect the antiunitary symmetry.
For example the two centers at 256 odd, $L/4$, first window
are $-0.89632\pi,-0.10368\pi$. Symmetry does not force the
largest pair peak to be at the symmetric midpoint if it splits.

The final columns of [the numerical table](peaks.txt) give
the ratio of the staggered window sums of connected $X'X'$
to $Y'Y'$ for each pair. They use **both** normal and anomalous
data. For the four-term 256-site ground branch the ratios
are $0.62$ to $0.67$ at separation two and $3.44$ to $4.16$
at separation three. Thus the larger staggered signals are
$Y'_{P_2}$ and $X'_{P_3}$ in the original physical axes.
These are both in the chirality symmetry class. The opposite
parity sector has the same preferences. Unequal lattice
overlaps by themselves do not determine unequal dimensions.

## Symmetry check for both separations

For the physical four-term chain the
[original-frame antiunitaries](../qubit_ir_cft_team_20261123/theory/THEORY.md)
give staggered $X'_{P_d}$ characters
$((-1)^d,(-1)^{d+1})$ under $(A,\Theta)$ using site-centered
inversion in the bulk. For $Y'_{P_d}$ both signs reverse.
Indeed $A$ gives a factor $(-1)^d$ on a pair, while $\Theta$
gives a minus and changes its starting site from $j$ to $-j-d$.
Complex conjugation flips the explicit $i$ in $Y'$.
Thus the two candidate blocks of staggered measurements are
$$
      (Y'_{P_2},X'_{P_3},\kappa_2),\qquad (X'_{P_2},Y'_{P_3}).
$$
The $A$ sign is exact also for the open chain. A cross-block
equal-time product at disjoint sites is Hermitian and odd
under $A$, so its expectation vanishes in an $A$-invariant
state. This gives a phase-sensitive contraction check. The
assignment of either block to a particular continuum primary
would require additional evidence.

## Reproduction

Codex (GPT-6), 2026-12-19. [Frequency script](peaks.py),
[full output](peaks.txt). With NumPy and SciPy run
`python3 peaks.py ../../runs/typhon/cd-pair-inventory-20261219a/results`
in this folder after fetching the survey. Runtime about two
seconds locally. The same script accepts a directory of
remeasured matrix files followed by the argument `matrix`.
These data are from different states and lengths than the
historical 384-site fit. They do not recover its missing
optimized momentum or establish asymptotic scaling.
