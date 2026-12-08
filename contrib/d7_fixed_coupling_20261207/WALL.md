# Conserved marker parities, a movable dimer, and the energy of a shifted interval

**[Proved and independently checked.]** In the physical seven-state trimer, the parities of the numbers of markers between consecutive data letters form an exactly conserved cyclic word. In the target block they force an isolated marker whenever two markers leave an otherwise perfect trimer. There is a trial state of the full finite-coupling Hamiltonian that transports such a pair across an arbitrarily long interval, stays in the same conserved block, and forces a singleton at the donor. Its energy above that block's ground energy is at most $C_n\lambda^2/U=C_n t^{22}$, uniformly in window and ring length. This upper bound gives neither a positive interface tension nor a thermodynamic ground-sector selection theorem. A separate finite-ring calculation finds a strictly negative local hopping coefficient out of a perfect mask at order $t^{34}$.

Use the seven physical letters and all transitions of the trimer, with the optional repeated imaginary exchange $i\chi\tau g^2(|10\rangle\langle01|-|01\rangle\langle10|)$. A datum is either $0$ or $1$, written $d$ when its value is immaterial. A head is any of $A,B,X_A,X_B$. Use $a=4$, $0<w\le1/2$, fixed $D\ge1$, $g=t$, $U=t^{-12}$, $h=t^{-3}$, $\lambda=t^5$ and $\tau=t^{28}/4$. The variational bound uses the positive chemical potential and packet hypotheses in the physical energy bound. All constants may depend on the fixed controls and $n$. [Physical bond](../d7_wall_compression_20261207/TRIMER.md) · [Physical energy bound and trial](ENERGY.md)

## The conserved word

Label the data positions in cyclic order, tracking their positions through swaps with heads. When two data values exchange, keep the positional tags on the same sites. Let $w_i$ and $c_i$ count markers $W$ and heads in the open gap from datum $i$ to the next datum. A marker cannot hop across a datum. A port creates or removes two markers in a single gap. A datum crosses only a head, which adds no marker to either of its neighbouring gaps. The bridges and switches leave the marker count of every gap unchanged. These observations apply to each directed matrix element, including the conversion and the imaginary exchange. Consequently

$$
  (\epsilon_i)_i=(w_i\bmod 2)_i\quad\text{up to cyclic rotation}
$$

is an exact invariant. Its diagonal sector projectors commute with the full Hamiltonian at every coupling. Empty gaps have parity zero. A single datum gives one gap around the ring. With no data the separate conserved data count applies and there is no gap word.

Write $K=N_W+N_C$ for the conserved nondata count, $O=\sum_i\epsilon_i$, $A=\#\{i:w_i=1\}$, and $P_+=\sum_i(w_i-3\epsilon_i)_+$. In every word with data,

$$
  2A=3O-K+N_C+P_+,\qquad A\le N_1^W .                                  \tag{1}
$$

Indeed the deficit $(3\epsilon_i-w_i)_+$ is two precisely at $w_i=1$. The only $W$ in such a gap has no $W$ neighbour, even if the gap also contains heads. Here $N_1^W$ counts physical singletons. Equation (1) and the physical lower form already exclude some sectors uniformly. With $q=4h^2/U$, $C_0=16/(2-q)$, $d_-=\max(e,0)+|\chi|$ and $\nu\ge0$,

$$
 E_{\rm sector}-E_0\ \ge\
 \frac{\lambda^2}{2U}(3O-K)_+-(C_0+d_-g^2)\tau L ,
$$

since the unrestricted all-data zero trial has energy zero. A positive extensive right-hand side excludes that sector from the thermodynamic ground energy. It does not compare isolated defects.

On a ring of length $L=pJ$, $p=n+3$, the target necklace has $Jn$ data, $J$ odd gaps equally spaced every $n$ data, and $K=3J$. Thus $2A=N_C+P_+$. If there are no physical singleton markers, then $N_C=P_+=A=0$ and every odd gap has three adjacent markers while every even gap is empty. These are precisely the $p$ target masks, with arbitrary data values. In any configuration in the same block the number of gaps with $(w_i,c_i)\ne(3\epsilon_i,0)$ is at most

$$
 A+P_+/2+N_C=2A+N_C/2\le3N_1^W .                                       \tag{2}
$$

The packet of the physical energy bound lies in this necklace, since each component is reached from its target word by allowed local moves or tree propagation. For every fixed sufficiently small $t>0$ and all sufficiently long compatible rings, the block minimum obeys $E_\star\le0$, also if restricted to its additive-charge-zero subspace. In a ground density matrix in this block, the physical bound gives

$$
 \rho_C=\langle N_C\rangle/L\le4(C_0+d_-g^2)\tau,\qquad
 \rho_1=\langle N_1^W\rangle/L\le(C_0+d_-g^2)h^2/(4U).
$$

Thus the mean number of anomalous gaps per physical site is at most $3\rho_1=O_n(t^6)$. Multiplying by $p/n$ gives the bound per gap. A low density of such gaps permits large intervals on different translates, and membership of the unrestricted ground state in this block is open.

This also controls **physical windows**. Include the starting datum in each gap interval. If $B$ gaps are anomalous, their total physical length is at most $4B+P_++N_C=4B+2A\le14N_1^W$. Indeed each regular interval has reference length $1+3\epsilon_i\le4$, and the positive excesses in $W$ and heads sum to $P_++N_C$. At most $14N_1^W+(\ell-1)B$ starts of an $\ell$-site window hit these intervals. A window missing them agrees with some translate of the ideal pattern. In a translation-invariant target-block ground state the probability of an incompatible window is therefore at most $(3\ell+11)\rho_1$. For the distribution of the local marker, head and data **categories**, the total variation distance from the uniform mixture of ideal translates is at most $[3(\ell+p-1)+11]\rho_1$ for $L\ge\ell+p-1$. To see this, average any window event over $p$ consecutive starts. If the encompassing $(\ell+p-1)$-window misses the anomalous intervals, the orbit average takes its ideal value. This proves convergence on each fixed window also when the thermodynamic limit is taken before $t\downarrow0$ in the chosen sector. The estimate grows with the observation length.

## Exact staggered data density on headless words for odd $n$

Let $n$ be odd and $p=n+3$ even. In the entire headless target necklace at $K=3J$, define the bare staggered data density

$$
 B_\pi=\frac1L\sum_{j=0}^{L-1}(-1)^j P_{{\rm data},j}.
$$

For a data position $x_i$ put $s_i=(-1)^{x_i}$. Consecutive positions in a headless word satisfy $s_{i+1}=(-1)^{1+\epsilon_i}s_i$. Group the data into blocks starting immediately after an odd gap. Within each block the $n$ signs alternate and their sum is the initial sign, since $n$ is odd. Across its last (odd) gap the sign is preserved. Thus every one of the $J$ blocks gives the same sign. Across the cyclic cut the total multiplier is $(-1)^{J(n+1)}=1$, consistent with even $L$. Consequently $B_\pi$ takes exactly the values $\pm1/p$ on these words, and $B_\pi^2=p^{-2}I$ on their span, for arbitrary redistribution of pairs of markers.

This gives period-two Bragg weight in thermodynamic limits of **translation-invariant states wholly supported on this headless space**. For $B_{\pi,\ell}=\ell^{-1}\sum_{j<\ell}(-1)^jP_{{\rm data},j}$, the uniform average of its translates with the sign $(-1)^i$ is $B_\pi$. Convexity of the square then gives $\langle B_{\pi,\ell}^2\rangle\ge p^{-2}$ for every $\ell\le L$. One can first take a local thermodynamic limit and then increase $\ell$. This detects a period-two component. Full primitive period $p$ would require further information.

Two heads can erase this staggered sum in the **same exact sector**. Take even $J$ and the all-zero data target. Emit $X_A B$ on the last pair of one trimer, leave $X_A$ at the donor, and walk $B$ to just after the three markers of the opposite trimer, $J/2$ cells away. The data parities reverse on exactly $J/2$ complete blocks. The donor now has one $W$ and one head, the receiver three $W$ and one head. The final word obeys both exact charges, has zero high penalties and has $B_\pi=0$ with $N_C/L=2/L$. Translation averaging it gives the same zero squared staggered density on that ring. At fixed even $J$, periodically repeat the whole word on larger rings and average its translates. This limiting state has zero staggered Bragg weight because its period contains zero staggered sum. Its positive head density $2/(Jp)$ can be made arbitrarily small by the choice of $J$. This is a kinematic counterexample to inferring a fixed-coupling Bragg peak from a small mean head density. It makes no claim that this word minimizes energy. The coordinator proposed the headless identity; the research lead and independent auditor checked its cyclic sign, its thermodynamic implication and this physical path. [Literal finite-word check](wall_moves.py)

## A finite-coupling upper bound for transferring two markers

Choose a translation-invariant ground density matrix in the target block above, minimizing either over additive charge or in the charge-zero block. Translates of a restricted ground state can be averaged. Let $N_{CC}$ count directed nearest-neighbour bonds with a head at both ends and $\rho_{CC}=\langle N_{CC}\rangle/L$. One additional square bound gives

$$
 \rho_{CC}\le 8\lambda^2/U^2+2d_-\tau g^2/U.                              \tag{3}
$$

Allocate $U/2$ of each relevant head-pair diagonal to its signed port. The debit per $WW$ is at most $4\lambda^2/U$ from the two orientations. Allocate the $sW$ penalty to its ordinary bridge, at cost at most $h^2/U$ per $Ws$. The latter is absorbed in the head mass since $a-(2+1+|g|)-h^2/U\ge0$ at $t\le1/2$. Dropping the positive chemical and termination terms leaves $H\ge (U/2)N_{CC}-(4\lambda^2/U+d_-\tau g^2)L$. Using $E_\star\le0$ proves (3).

For any $4\le m\le L-3$, project sites $-1,0,1,2,3$ onto the motif $dWWWd$ and sites $m,m+1$ onto the absence of heads. Site labels are cyclic. Denote this projection by $Q$. By (2) each configuration has at least $J-3N_1^W$ such donor motifs, one at each regular odd gap. Translation invariance and the union bound give

$$
 p_Q=\langle Q\rangle\ \ge\ p^{-1}-3\rho_1-2\rho_C .
$$

Fix $t$ sufficiently small that the right-hand side is at least $1/(2p)$. In the normalized projected state rotate the physical sites $1,\ldots,m$ left by two positions. This moves its first $WW$ to the far end across all intervening letters, adds two markers in the receiving gap and subtracts two from the donor. The datum at site $3$ starts inside the window and the datum at site $-1$ stays outside, so these gaps are distinct. The rotation preserves the necklace on every projected word, as well as both additive charges. The result has a pinned physical singleton at site $0$ between two data letters. The interior word has been shifted by two physical sites.

For the normalized trial energy $E_{\rm trial}(m)$ one has

$$
 0\le E_{\rm trial}(m)-E_\star
 \le \frac{14[2(1+|h|)\rho_C+\sqrt{2}|\lambda|\sqrt{\rho_{CC}}]}
              {p^{-1}-3\rho_1-2\rho_C} + 6|\chi|\tau g^2
 = O_n(t^{22}).                                                            \tag{4}
$$

To see the projection cost, write the projected excess energy as $-\operatorname{Re}\langle QH(1-Q)\rangle/p_Q$, using the ground-state eigenvalue equation on the support of the initial density matrix. At most fourteen old bonds meet the seven projected sites. The diagonal, conversion, switch and data exchange commute with $Q$. The walk and bridge on any one bond are supported on the presence of a head at one of its ends, a projector commuting with $Q$ and of expectation at most $2\rho_C$. Cauchy–Schwarz bounds their cross term by $2(1+|h|)\rho_C$. For a port, the $Q$ side must be $WW$ since the bond meets a projected head-free site. The signed source has norm $\sqrt2$, so this cross term is bounded by $\sqrt2|\lambda|\sqrt{\rho_{CC}}$.

The rotation exchanges the three old ordered bonds $(0,1),(2,3),(m,m+1)$ for $(0,3),(m,1),(2,m+1)$ in the original coordinates. The sum of all onsite terms is invariant. Every cut endpoint is head-free in the projected state, so the only possible nonzero contribution on these six bonds after omitting onsite terms is the data exchange. This gives the last term in (4). The bounds $\rho_C=O_n(t^{28})$ and $\rho_{CC}=O_n(t^{34})$ give the stated scale. The trial is not assumed orthogonal to the ground space. Its far gap might already have had a defect. An energy lower bound above the dressed ground energy for this separated pair remains open.

## Local motion and a finite-ring matrix element

A pair crosses a datum in four elementary transitions. For $s=A,B$ and the opposite ordinary species $\bar s$ these are

$$
 WWb\ \to\ X_s\bar s b\ \to\ X_s b\bar s\ \to\ bX_s\bar s\ \to\ bWW .
$$

The product of the four microscopic entries is $\lambda^2 w(-1)^b$ for either orientation. Applying these steps at successive data sites, always taking the last pair of the current marker run, transports two markers across any number of data. From a perfect target the intermediate neutral words have one donor singleton and either two markers in an originally even gap or five in a different odd gap. Their excess in the first diagonal Schur coefficient is exactly $\lambda^2/U$ independent of distance. This leading coefficient belongs to the successive reduction. Equation (4) applies at the actual couplings.

There is a signed matrix element at the next motion scale. Take $n\ge2$, $J\ge2$, the all-zero target word $u$, and let $v$ result from sliding the last $WW$ of one trimer across its first following zero. Let $H_{\rm neu}(0)$ be the zero-energy Feshbach operator on **all** neutral (headless) words in the conserved block, eliminating only states with heads. For the physical schedule, at each fixed $L$ and fixed carrier and data controls,

$$
 \langle v|H_{\rm neu}(0)|u\rangle
 = c_n\,\lambda^2/U^2+o_L(t^{34}),\qquad c_n\le -2w/(2a+D+1)<0 .           \tag{5}
$$

Here is the expansion through this order. Denote by $P$ the zero-high-penalty space, $Q_h=1-P$, $N$ the neutral space and $P'=P-N$. Write $K_h$ for the dimensionless high-penalty count, $V$ for the unit port, $B$ for the unit bridge and $A_0$ for the real unit/ordinary walks with their actual weights. On fixed $L$, expand the $Q_h$ resolvent about $K_h^{-1}/U$ on its range. The neutral-neutral term of order $\lambda^2/U$ is diagonal. A single bridge or a single walk between fresh adjacent pair words cannot turn one port placement into a different one. Other single fast terms are diagonal in the mask or preserve the head positions. The next high-only term is $O_L(\lambda^2h^2/U^3)=o(t^{34})$. The physical field and current are mask preserving.

The two leading maps from $N$ into $P'$ after eliminating $Q_h$ are $-(\lambda/U)(h S_B+S_A)$, where $S_B=P'B Q_hK_h^{-1}Q_h VN$ and $S_A=P'A_0Q_hK_h^{-1}Q_h VN$. A switch or conversion alone cannot separate the adjacent source heads. All additional source terms are $o_L((\lambda h/U)t^6)$, since corrections from the high resolvent are relatively $O_L(h/U)$ and an extra physical port costs at most $O_L(\lambda/h)$ relative to the bridge. The free low resolvent $R_g$ on $P'$ retains $g$ and preserves each marker mask and the number of heads in every interval. The positive head mass bounds it at fixed $L$. A bridge source sends the two heads into distinct intervals sharing its surviving central $W$. At least three fixed markers survive here. A second bridge source into those intervals must restore the same mask. A walk source sends both heads into one interval, so mixed bridge/walk returns vanish even with $g$. [Two-interval geometry](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md)

The possible order-$h^2/U$ correction to the low Hamiltonian is $-(h^2/U)P'B Q_hK_h^{-1}Q_h BP'$. This operator is diagonal. The emitting low word contains $Wsb$ with $b$ a datum, because $sW$ and head-head are forbidden. After $Wsb\to sWb$ only undoing that bridge can restore zero penalty with one further bridge. Moving $s$ left across another $W$ still leaves $sW$. Hence this correction between two bridge-source resolvents remains mask preserving. All other low-block corrections are $o_L(t^6)$, from mixed high couplings of order $h/U$ or smaller and the weak fields. The fixed-volume Neumann expansions apply for sufficiently small $t$, and the two original Schur eliminations in succession equal the Feshbach operator in (5).

It remains to evaluate $-\langle v|S_A^\dagger R_0 S_A|u\rangle$; replacing $g=t$ by zero in this coefficient costs $o_L(1)$. To share the same remaining marker positions the two sources must remove their overlapping moving pairs. Each fresh emission has high count one. The two direct sources share the low word $W X_s 0\bar s 0$ near the moved pair, with amplitudes $-w$ and $-1$ times the common port sign. The second following zero is why (5) takes $n\ge2$. In this bounded interval the two head species keep their order at $g=0$. With all-zero data, the carrier Hamiltonian has nonpositive off-diagonal entries and a positive gap. Its inverse is entrywise nonnegative by the resolvent walk expansion. The diagonal inverse at the common word is at least $1/(2a+D+1)$ by the diagonal inverse inequality. Every same-orientation contribution has the same sign and the opposite orientations have disjoint species order. Counting both proves (5).

At $w=1/2,D=1$, exact rational solves give $c_2=-8/79$ and $c_3=-179060/1758317$. These rail parameters test the coefficient formula. The scalar selector and Fermi-band hypotheses impose additional requirements on $w,D$. The remainder in (5) can depend on $L$. A four-flip path alone would not establish a nonzero coefficient after summing virtual walks.

## Connecting translates on a finite ring

A winding path connects a neutral target word to its one-site translate even at $g=0$. Start the cyclic word at the last pair of a trimer, giving $WW K$ where the last letter of $K$ is $W$. Emit $X_s\bar s$, use the preceding $W$ to switch $X_s$ into ordinary $s$, then walk $\bar s$ clockwise across the whole of $K$ by the data walks and ordinary bridges. The last $W$ of $K$ is now immediately left of $\bar s$. Switch $\bar s\to X_{\bar s}$ and absorb $X_{\bar s}s$ across the periodic cut. The result is the one-site left translate in $L+2$ elementary transitions and uses at most two heads. Alternatively one dimer circuit through all $Jn$ data gives the two-site translate in $4Jn$ transitions. These paths give graph connectivity. Summed tunneling amplitudes, finite-ring uniqueness and the existence of $p$ pure infinite-volume states need separate arguments.

## Checks

The local checker reuses the physical bond table and adds the optional current. It exhausts the 76,832 directed six-site checks of the necklace, checks the counting identity with heads on three rings, exhausts the odd-gap marker-pair distributions and checks the two-head staggered counterexample at $n=1,3,5$ and $J=2,4$, replays both winding paths with occupied and empty data, and computes (5) with rational arithmetic for $n=2,3,4$. It uses the Python standard library and takes a few seconds locally. A separate GPT-6.2 Astra auditor using Max reasoning derived the reduced-word invariant and checked the domain and coefficient arguments. [Checker](wall_moves.py) · [Output](wall_checks.json)

~~~sh
python3 contrib/d7_fixed_coupling_20261207/wall_moves.py
~~~
