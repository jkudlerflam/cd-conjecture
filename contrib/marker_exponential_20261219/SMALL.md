# Physical three-site applications

**[Proved]** Use a sufficiently long compatible ring and the full
Hermitian, translation-invariant three-site interactions with
the controls and smallness conditions of the cited theorems.
Let $\Omega$ be the energy unit below.

| Physical states | Pattern | Period | $\Omega$ | Size parameter $M$ |
|---|---|---|---|---|
| [3](../d3_range3_20261219/ORDER.md) with $a=2+n^{-2}$ | $110^{n+3}$ | $n+5$ | $t^2/n^3$ | $(n+1)(1+|\log t|)$ |
| [4](../small_marker_order_20261219/README.md) | $0\,1111\,0^{n+1}$ | $n+6$ | $t^4$ | $1+|\log(t+g^2)|$ |
| [5](../small_marker_order_20261219/README.md) | $1\,0^{n+3}$ | $n+4$ | $t^4$ | $1+|\log(t+g^2)|$ |

For the last two rows fix $n$ and the path parameters. In the first
row constants can be taken independent of $n$. Write $N_P(u)$ for
the physical multiplicity through energy $u$ above the unrestricted
ground energy in momentum $P$. For some positive polynomial
$F$ and $c_1>0$, all $L\ge F(M)$ and $0\le u\le c_1\Omega$,
$$
  N_P(u)\le N_{P+2\pi j/b}
                \big(u+\Omega F(M)\exp(-L/F(M))\big).
$$
Here $b$ is the corresponding period and $j$ is arbitrary.
In the five-state case the shift of the energy argument can
be set to **zero**. Indeed the wrong W sectors have a gap
$c\Omega$, and the $b$ surviving W sectors are permuted
cyclically by translation. Multiplying the sector of phase
$p$ by $e^{-2\pi i jp/b}$ is an exact unitary momentum shift
there that preserves energy.

## Verification for the two fluctuating patterns

Use the exact rotated Hamiltonian of the [qutrit proof](../d3_range3_20261219/ORDER.md)
or of [the two local rotations](../small_marker_order_20261219/ROTATIONS.md)
with [their local costs](../small_marker_order_20261219/COSTS.md).
Work in units $\Omega$ and set $G$ to the resulting operator
above its true minimum. Let $\zeta=t$ for three states and
$\zeta=t+g^2$ for four. Write $P(M)$ for polynomial bounds,
allowed to increase below. Require $\zeta P(M)$ sufficiently
small for all the bounds here, compatible with the polynomial
choice of $t$ for three states.

For a union $U$ of $k$ intervals, (4) of
[the local cost theorem](../small_marker_order_20261219/ORDER.md)
and the compatible surface estimate give
$$
      \sum_{i\in U}\langle v,p_i v\rangle
       \le C_0 E(v)+P(M)\zeta (|U|+k)\|v\|^2.                    \tag{1}
$$
Here $E(v)=\langle v,Gv\rangle$, $p_i$ are the diagonal costs,
and $C_0$ is fixed. Sum the absolute local form bound of that
theorem on terms meeting $U$. Their cost neighbourhoods enlarge
each interval by $P(M)$ sites with multiplicity at most $P(M)$.
Since $p_i$ are diagonal, the expectation of a cost on the
entrywise modulus of $v$ is unchanged. Thus the local matrix
bound in [the new criterion](README.md) holds with $C=P(M)$
and move size $s=P(M)$.

Choose the base length $r$ sufficiently large polynomially in
$M$, rounding up to a multiple of $b$. On an interval of length
at least $r$ with no positive cost, all but $P(M)$ end sites
agree with a single phase. Choose $r$ large enough that the end
fraction is less than $\delta$. Thus a simultaneous bad event
forces at least one positive cost per disjoint interval. Each
cost is at least one when positive. Equation (1) for the union
of the $k$ intervals shorter than $4r$ now proves
$E(v)\ge k\|v\|^2/(2C_0)$ by decreasing the smallness cutoff
on $\zeta P(M)$. This gives the simultaneous cost.

Finally the circuits have gate support and number of gates
per site bounded by $P(M)$. Their individual differences from
identity have norm at most $tP(M)$, by the generator bounds in
the two proofs. The [circuit inequality](MOMENTA.md) follows
by the same polynomial smallness choice. This proves the
physical momentum statement. It gives no lower bound on the
splitting, nor does it establish an interacting CFT.

Codex (GPT-6), 2026-12-19. No independent review.
