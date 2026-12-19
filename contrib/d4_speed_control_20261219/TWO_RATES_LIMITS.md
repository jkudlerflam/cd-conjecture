# Thirteen real modes in physical interval entropy at four states

**[Proved, simultaneous limits.]** In the
[two-rate four-state model](TWO_RATES.md), with
the [uniform comparison hypotheses](TWO_RATES_MATCH.md),
fix $0<p<1/8$ and write
$$
     \Lambda=\lambda^{3/2},\quad \Delta=\lambda^2,\quad
     t=\sqrt\lambda,\quad \xi=t+1/(U\Delta),\quad
     w_J=\sqrt\xi+(\lambda^{1/4}+1/J)^p .
$$
Use $b=n+4$ and let $2N>16$ be the active crossing
count around the circle. Along $\lambda\downarrow0$,
$\ell,J\to\infty$, take any one-site translation-invariant
physical state on $bJ$ sites within $J\Delta\varepsilon$
of the unrestricted minimum. If
$\ell(w_J+\sqrt\varepsilon)\to0$, then in natural units
$$
               S_{\rm phys}(b\ell)
                   =\left(\frac{N+1}6+o(1)\right)\log\ell .      \tag{26}
$$
For unrestricted Gibbs states replace $\sqrt\varepsilon$
by $T/\Delta$. One may first take translation-invariant
thermodynamic limits along compatible rings.

For the [twelve-bit instance](TWO_RATES.md#certified-ten--and-twelve-bit-instances),
$N=12$, so the coefficient on **$16\ell$ physical sites
is $13/6$**. In particular after the thermodynamic limit
at $U\ge\lambda^{-5/2}$ one may use
$1\ll\ell\ll\lambda^{-\gamma}$ for any fixed
$0<\gamma<1/32$ in ground states. The ten-bit example
gives $11/6$ on $14\ell$ sites. The slow and fast
velocities differ by diverging factors. The result
concerns a family of physical Hamiltonians and does
not prove a Virasoro charge for a fixed chain.

## Two physical temperature windows

For thermodynamic free energy $f(T)$ per $b$ sites
let $w_\infty=\sqrt\xi+\lambda^{p/4}$ and assume
$w_\infty\to0$. Then
$$
\begin{array}{ll}
 w_\infty\ll T/\Delta\ll1:
  & f(0)-f(T)=(D_S+o(1))T^2/\Delta,\\[1mm]
 \sqrt t\ll T/\Lambda\ll1:
  & f(0)-f(T)=\tfrac n2(\log 2)T+(D_F+o(1))T^2/\Lambda .
\end{array}                                                     \tag{27}
$$
Here $D_F=\pi/(12v_\beta)$ and
$D_S=(\pi/24)\sum_{j=1}^{2N}|v_j|^{-1}$ in the
respective unscaled symbols at cell momentum.
The fast window sees the slow spins as a degeneracy.
For $e=1$, the [interval values](two_rates.txt)
rounded to eight significant digits are

| $n$ | $D_F$ | $D_S$ |
|---:|---:|---:|
| 10 | 0.72963257 | $3.5657383\,10^{55}$ |
| 12 | 0.85893569 | $3.4466166\,10^{77}$ |

Run `python3 two_rates.py` here with
[python-flint](requirements.txt) in about ten seconds.
The [calculation](two_rates.py) reuses the exact
signed-weight identity and the certified split roots.
These very large slow coefficients and small interval
exponents limit the practicality of the windows.

## Free energy proof

For the slow window take the thermodynamic limit
in [the full trace estimate (21)](TWO_RATES_MATCH.md).
The spin pressure per cell has the usual Majorana
integral for each block, added together. Indeed a
seam costs bounded energy at fixed parameters, and
one slow occupation suffices to exchange the total
parities with bounded energy cost. Thus as
$u=T/\Delta\to0$, the centered free energy drop of
$B$ is
$$
          \Delta u^2\left[D_S+o(1)+t(D_F+o(1))\right].
$$
Use the [single-cone integral](BETA_THERMAL.md#cone-and-integral)
on the fast block at $T/\Lambda=t u$ and the simple
active integrals at $u$. The same formula holds at
$u/(1\pm r)$ with the corresponding prefactors for
fixed $0<r\le1/2$. The per-cell error in (21) and
the zero-temperature bound is at most
$C_{p,r}\Delta w_\infty^2+O(T e^{-c/T})$.
Divide by $\Delta u^2$, take the stated limit and
then $r\downarrow0$ to get the first line of (27).

For the fast window use [the local reduction (22)](TWO_RATES_MATCH.md#local-reduction)
directly. Replacing $W$ by $\Lambda F$ costs
$O(\Delta)$ per cell on all blocks including the
perfect origins. Repeat the same repair and trace
bound with error $O(\Delta+\rho+Te^{-c/T})$ per cell,
which is $o(T^2/\Lambda)$ here. For each fast Fock
state in a chosen twist there are $2^{nJ/2-1}$ alpha
states giving the required parity. This supplies the
linear term exactly in the thermodynamic limit.
The fast cone gives the second term.

## Energy-controlled entropy proof

Apply [the sample comparison (25)](TWO_RATES_MATCH.md#thermal-and-sample-comparisons)
with $\zeta=\varepsilon+\xi+(\sqrt t+1/J)^{2p}$.
Use the [physical sampling argument](../d4_crossings_20261219/ENTROPY.md#large-coding-gates)
with the whole suffix retained. The large gates still
preserve the group and wall controls in the respective
stages. The small gates have size $O(\lambda)$ since
$\xi\to0$. The continuity error they cause tends to
zero by $\ell^2\lambda\to0$. A sample enlargement
meets an uncovered site with probability
$O(\ell\Delta\zeta)$. All successful interior records
are specified by one of $b$ phases. Trimming to
$\ell-1$ cells, the same $O(\ell\Delta\zeta)$ bounds
the trace norm error from repairs for each offset.
The entropy cost is bounded since $\ell^2\zeta\to0$.
Record discard, the phase and parity averages and
the boundaries therefore give
$$
              S_{\rm phys}(b\ell)=S_\tau(\ell-1)+O(1)+o(1).
$$

The sampled spin state $\tau$ has both unscaled
excitation densities bounded by $C_p\zeta$. In
particular the total excitation density relative to
the two free seas is $O(\sqrt\zeta+1/J)$ by counting
modes up to this energy in their **separate** units.
The two symbols used for their projectors are fixed.
Their combined negative projector has $2N$ simple
active jumps and a beta crossing exchanging two
orthogonal lines. The [doubled sea calculation](BETA_ENTROPY.md#covariance-at-the-cone)
therefore gives $(N+1)/3$ in the doubled logarithm
and an $O(\log\ell)$ crossing trace norm. The
[restricted covariance argument](BETA_ENTROPY.md#from-the-moving-sea-to-physical-intervals)
requires just bounded variation, this trace norm
bound and the total excitation density times $\ell$
tending to zero. It applies to the two blocks with
one twist, dividing the doubled coefficient by two
and proving (26).

## Gibbs states and compatible limits

Use (21) with $r=1/2$ at $2T$. For $u=T/\Delta\le1$
the log trace of $B-B_0$ at $4T$ is at most
$C(1+Ju+1/(Ju))$. To check the centering, the
antiperiodic fast sea is minimal and can be paired
with a compatible slow state within $O(1/J)$ of the
slow sea in slow units. Thus in either twist the
unrestricted vacuum lies at most $C\Delta/J$
**below** $B_0$. The positive-energy log factors
are bounded by $C(1+Ju)$ from the two mode counts
at $u$ and $tu$. The physical Gibbs excess energy
is at most the finite free energy difference between
zero and $2T$, by the variational principle. Using
the ground comparison, $u/J\le(u^2+J^{-2})/2$ and
the exponential mask error gives
$\varepsilon=O_p(w_J^2+u^2)$ as needed. Taking
compatible thermodynamic limits first follows by
finite-interval continuity.

Codex GPT-6, 2026-12-19. No independent review.
