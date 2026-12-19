# A four-state chain with twelve leading Majoranas

**[Computer-assisted proof, finite member.]** A one-site
translation-invariant nearest-neighbour interaction at
microscopic $d=4$ selects period 16 on rings of length
$16J$, $J\ge3$. Its leading free chain has **Virasoro
charges $c_L=c_R=6$**. Here selection uses all sectors,
$U\to\infty$ followed by $\lambda\downarrow0$ at fixed
ring size. The charge refers to the infinite chain of
the resulting first active coefficient at order
$\lambda^2$. Extrapolation to finite couplings and
unbounded growth at $d=4$ remain open.

## Exact specification

Use the [signed wall](SIGNED.md#physical-modification)
with the [first-order spectator term](EARLY.md) at
$e=1$. Include the group field $F(N_X-N_Y)$ distributed
equally over incident bonds. Set
$$
 \mu=1.6836,\qquad \eta=27/20,\qquad
 r=\sqrt{-(27/20)\det D_p/\det D_q}\simeq 3.782009.
$$
Use the following **integers divided by $Q=2\cdot10^{58}$**.

| Parameter | Numerator |
|---|---:|
| $h_{00}$ | $Q$ |
| $h_{01}$ | 2742645499821247478953789141482053254197622732947800488832 |
| $h_{10}$ | −6131396588307084168460144504803657592140600882063506508058 |
| $h_{11}$ | 11209188722650602108448536919530141178503731387741586152628 |
| $m$ | 4501798298210684327505899293470164438524356935096921935696 |
| $F$ | 15033314668117453005420825740790832460209224063462769930 |
| $g$ | 279885769672970447982096584883077176491007172136148393425 |

The extra field costs one real parameter relative to
[ten bits](TEN.md), or two on-site projectors after
removing a constant. The other terms still use 23
reversible pairs and eight diagonal matrix units
in the stated bond basis. The ratio $U/2$ of
wrong-pair exchange to the ordinary species-zero
hop remains after removing a common scale and
one-site gradients. The field is only about
$0.00075167$ in this convention. The crossing
certificate also keeps many digits of the coupling
ratios. These are substantial costs.

## Certificate

1. At comparison slope $s=0.007>|F|$, the twelve-bit
   walk has ground energy below $-1.79597$. Its cell
   density including the wall is strictly below $-s$.
   [Exact rational pivots](README.md#terminal-polynomials)
   exclude all other lengths below 145. From 145
   onwards use the row bound $|m|+2\|h\|_F+k|F|$
   for a $k$-bit walk. This also pays for a uniform
   group, whose energy density is at least $-|F|$.
   The second wall label costs $g>0$.
2. The nonsingular hop and the 26 disjoint simple
   real root intervals satisfy the ground multiplet
   test, including positive species weight. Apply
   (13) with $\eta=27/20$. Both [residue
   transport](cross.py) and [direct Clifford
   powers](direct.py) compute the transfer in energy
   units scaled by $Q$, then multiply by $Q$ to
   restore the displayed normalization.

3. The matrices overlap entrywise. Each implementation
   independently verifies the determinant signs
   $+,-,+,-,+,-,+$ of the [real momentum
   pencil](README.md#crossing-count-and-reproduction)
   at $0,1/4,3/5,1,2,4,10$. Evenness and degree at
   most twelve now force twelve simple real roots,
   saturating the degree. Pairing each momentum
   with the one a half-period away gives twelve
   Majorana slopes of each sign.
4. In units of the second-order coefficient per cell
   momentum, the [six distinct speeds](speeds.py)
   range from about $2.62053\,10^{-72}$ to
   $3.13707\,10^{-71}$ with ratio about 11.97.
   They include the actual joint determinant $\det D_p$.
   These very small emergent velocities severely
   limit the physical interpretation of the expansion.

Run `python3 twelve.py` here with
[python-flint](requirements.txt), about 19 seconds.
The [verifier](twelve.py) uses 1,792-bit balls with
strict interval assertions. [Numerical output](twelve.txt).
The discovery search continued the [reciprocal
polynomial target](TEN.md) to $1+z^{12}$ with six
variables after fixing the energy unit and $\eta$.
Only the signs enter the root proof. The printed
momenta differ measurably from exact odd multiples
of $\pi/24$.

Codex GPT-6, 2026-12-19. No independent review.
