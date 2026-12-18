# Two eliminations and one virtual turn

Use the [literal six-state bond](README.md) on a fixed ring. All
bounds with subscript $L$ can depend on the ring and the finite
controls. Write $N_W,N_{WW},N_{WWW}$ for cyclic pattern counts.
A **neutral** word has no carriers, with arbitrary data and markers.
All energies of interest tend to zero. The estimates below are
operator norm estimates on the indicated spaces, before restricting
to particular data occupations.

## Removing the adjacent carriers

There is a uniform-in-$t$ gap on the compression to words with at
least one carrier, for $t$ small at fixed $L$. Here and below a
compression is a principal block. First omit the $WW\leftrightarrow XA$
source. For the switch $-k$ the diagonal $D$ on $WX$ and $+1$ on
$WA$ give a positive square since $k^2=D$. Even retaining $D/2$
on $WX$ costs at most one additional unit on $WA$. With half the
penalty available on both $WX,AW$, the bridges cost at most
$O(h^2/D)$ per incident carrier by completing squares, leaving
a positive fraction of each penalty. Each B with $j$ incident
markers has at most $2-j$ walks against diagonal
$a+2R-j(1-\rho)R$. Each X has at most two walks. Each A retains
at least $a-2w-1\ge1$ after the switch allowance. The conversion
costs at most $t$ per carrier. Thus a positive gap remains. The weak
exchange and the marker terms have norm $O_L(t^7)$. Reinserting
the emission on the compressed space costs $O_L(k^2/U)=O_L(t^7)$
by using half the adjacent-pair penalty, again by a square on each
bond. The same estimate bounds the full bottom from below by
$-O_L(t^7)$.

Let $V$ be unit emission from the neutral sector, so $V^\dagger V=N_{WW}$.
Every output has a uniquely placed adjacent $XA$. In a spectral
window $|E|\le C_L t^7$, elimination of the non-neutral sector
gives the neutral compression minus $k^2 V^\dagger(H_{\rm exc}-E)^{-1}V$
and the spectral subtraction $-E$. It suffices to compute the
inverse in the two-carrier sector. The coupling out of it to four
carriers has norm $O_L(k)$ and range supported on at least one
adjacent carrier pair. The compression of the higher-sector inverse
to that range is $O_L(1/U)$ by the preceding gap bound retaining
half of $U$. Thus its Schur correction in the two-carrier operator
is $O_L(t^7)$. The odd-carrier sectors decouple. The spectral
parameter, marker chemical terms and weak exchange in this inverse
are also $O_L(t^7)$.

Omit these corrections for the moment. Separate two adjacent
carriers from two separated ones. The matrix has the form
$$
 \begin{pmatrix}U I+D\Lambda+L_1 & B_*^\dagger\\
                 B_* & K\end{pmatrix}.
$$
Here $\Lambda$ counts $AW,WX$, $L_1$ is $O_L(k)$, $B_*$ is
$O_L(1)$ and $K$ is gapped. Indeed a switch changes no position,
and only bounded walks and bridges can separate a pair. Put
$Z=U I+D\Lambda$. The adjacent inverse block is
$$
 Z^{-1}-Z^{-1}(L_1-B_*^\dagger K^{-1}B_*)Z^{-1}
       +O_L(k^2/U^3).
$$
The full inverse applied to $V$ has norm $O_L(1/U)$ by the block
formula, also with the omitted $O_L(t^7)$ corrections. Thus by the
resolvent identity their energy effect is $O_L(k^2t^7/U^2)$.
The displayed inverse remainder contributes the same order since
$k^2/U=t^7$. In the middle term both outer $Z^{-1}$ factors on
emissions can be replaced by $1/U$ with relative error $O(D/U)=O(t^7)$
for bounded kernels. For $L_1$ only its emitted-word matrix elements
matter. They are diagonal and equal to $2a+2R$ per emitted pair.
No single transition takes one adjacent $XA$ output to another.
In particular the nominal $k$ in $L_1$ does not spoil this step.

On a fresh emission $\Lambda$ equals $j$, the number of markers
flanking the emitted pair. Use
$$
 -\frac{k^2}{U+jD}=-\frac{k^2}U+\frac{k^2 jD}{U^2}
              -\frac{k^2 j^2D^2}{U^2(U+jD)}.
$$
The sum of $j$ is $2N_{WWW}$. Including both physical marker costs
and the $2a+2R$ contribution leaves, in units of $\tau$,
$$
 \nu N_W+\frac{2D}{h^2}(N_W-2N_{WW}+N_{WWW})+Z_{\rm rem},
 \qquad
 Z_{\rm rem}=-\sum_{\rm pairs}\frac{j^2D^2}{h^2(U+jD)}.            \tag{1}
$$
The parenthesis counts singleton marker runs, also giving zero on
an all-marker ring. The last term is diagonal in the mask, of size
$O_L(t)$, and exactly constant across target masks and all their
data words. It must be retained until after selecting the packet.

Writing $Y=B_* V/h$ and $E_{\rm data}$ for the physical exchange
with directed coefficient $2iu$, the complete neutral operator in
units of $\tau$, before spectral subtraction, is (1) plus
$$
 -Y^\dagger K^{-1}Y+t^5 E_{\rm data}+O_L(t^7).                     \tag{2}
$$

## The separated-carrier block

Now let $P$ denote the zero-penalty space within $K$ and $Q=1-P$,
so $\Lambda\ge1$ on $Q$. In this space
$$
 K=D\Lambda+kS+H,\qquad
 S:\ WX\leftrightarrow WA\ \text{with coefficient }-1 .
$$
$H$ is bounded at fixed $L$ and includes walks, conversions, bridges,
the unit counterterm on $WA$, contacts and carrier costs. Both
switches and bridges vanish within $P$. Use $I_Q=(\Lambda|_Q)^{-1}$
extended by zero, and $\delta=k/D=t^3$. Eliminating $Q$ gives
$$
 K_{\rm low}=P H P-P S I_Q S P
  -\delta P (S I_Q H+H I_Q S)P+O_L(t^6).                          \tag{3}
$$
Indeed $D^{-1}=\delta^2$ and $k=\delta^{-1}$. The putative term
$\delta P S I_Q S I_Q S P$ vanishes. Each switch toggles the parity
of the number of $WX$ bonds. From a low word the switched $WA$
must be followed by a datum, since $AW$ and adjacent carriers
are excluded. Its image has just one penalty and can return in
one switch only at that site. Thus $P S I_Q S P$ cancels precisely
the counterterm on $WA$.

Write $K_0$ for the remaining compression of walks, contacts,
carrier costs and conversions. It preserves every marker position
and the carrier count in each intervening interval. The coefficient
of $\delta$ in (3) consists of two parts.

* With no bridge, the only way to remove the switched $WX$ besides
  the inverse switch is $WXb\to WbX$. Its two-step contribution
  is $WA b\leftrightarrow W b X$ with coefficient $-R(-1)^b$,
  projected to allowed endpoints. Denote this operator by $D_0$.
* A term containing one bridge moves one carrier past one marker.
  Denote the sum by $D_1$. It may change the mask.

The source after eliminating $Q$ is
$Y_P-\delta P S I_Q Y_Q+O_L(t^6)$ with $Y_P=P Y$, $Y_Q=QY$.
The direct high return is $O_L(t^6)$. Thus through the desired order
the negative return of (2) is the negative quadratic form of this
source with $(K_0+\delta(D_0+D_1))^{-1}$, expanded once in $\delta$.
The errors here are all in units of $\tau$.

## Which sources can interfere

A low escape from a fresh $XA$ is one of the following.

* The bridge from $AW$ gives $XWB$ of amplitude $\xi$, at the
  leftmost three markers of a run of length at least three. Any
  extra marker on their left would leave a $WX$ penalty. The
  bridge from $WX$ gives $BWA$ of amplitude $i$, at the rightmost
  three markers of such a run. A further marker on their right
  would leave an $AW$ penalty. Call the sum of these sources $S_3$.
* A data walk moves X to the left or A to the right. To end low
  neither side of the original pair may be a marker, since the
  unmoved carrier would otherwise be penalized or the walk
  impossible. These sources $S_2$ occur only at isolated dimers,
  with magnitudes $R/h,w/h$. Thus $Y_P=S_3+S_2$.

For $M\ge6$ material letters, track the cyclic order of the
material after erasing the data. The two heads have index distance
two for $S_3$ and one for $S_2$, up to orientation. The propagator
of $K_0$ preserves those indices. Hence these sources cannot mix at
order one. Two $S_3$ ends must use the same intervening marker and
restore the same three sites. To see this, the two occupied intervals
in the fixed remaining marker mask have a unique common marker,
and at absorption both of its immediate neighbours must again be
heads. Thus the $S_3$ return preserves the original neutral mask.
The $S_2$ return may move a dimer, but has no endpoint on the
target space.

On a target mask a one-bridge escape is always low. The other
escapes are high data walks with material distance one. The
source correction $P S I_Q Y_Q$ keeps that distance, so it
cannot connect two target masks through $K_0$. Inserting $D_1$
changes distance two to one or three, neither equal to two up
to orientation for $M\ge6$. Therefore the entire target-to-target
return is
$$
 -S_3^\dagger K_0^{-1} S_3+
 \delta S_3^\dagger K_0^{-1}D_0 K_0^{-1}S_3+O_L(t^6).             \tag{4}
$$
The first term is exactly scalar on the target code, even at
nonzero conversion, as proved in [the band calculation](BAND.md).
The second term requires one conversion per leg and its first
nonzero coefficient is of order $\delta t^2=t^5$. It too preserves
the target masks.

## Interpreting the packet

By [the selection proof](SELECTION.md) the leading comparison at
zero conversion has a positive gap in units of $\tau$ above the
target space. The extra singleton energy is nonnegative. In a fixed
ring the $O_L(t)$ change of the return and (1) preserve separation
for small $t$. Equations (1) and (2) have target-to-exterior
blocks of order at most $O_L(\delta)$ in those units, by the
source comparison at arbitrary conversion. A final Schur complement
therefore changes the target answer by $O_L(\delta^2)=O_L(t^6)$.
No inverse of a level spacing inside the target is used.

More precisely there is a scalar $E_*(L,t)$ given by the mask
terms (1) and the first term of (4), times $\tau$. The lowest
$(n+3)2^{n L/(n+3)}$ eigenvalues, with multiplicities, equal
$E_*(L,t)$ plus the eigenvalues of $\tau t^5$ times the free
spin operator on the translated codes, up to $O_L(\tau t^6)$.
All others are separated from this packet by at least
$c_L\tau$ for small $t$. This follows by inertia under Schur
complement at real spectral parameters throughout the packet
window, bounding the final remainder on both sides by its norm.
The initial compression is positive there, as is the eliminated
non-target neutral block. The same block equations show that the
packet approaches the stated headless subspace. This is a result
at fixed ring size.
