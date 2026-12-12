# Cd63a. What exact reconstruction of an interval can cost

## 1. [proved] Scope and statements

I get obstructions to two particular ways of proving the doubling inequality. In both cases the obstruction is a cost in the expectation of the Hamiltonian itself. There is no inference of a lower bound on \(E_{2L}-2E_L\). In fact the bonds giving the obstructions have small unrestricted doubling defects.

Write \(\rho_j\) for the ordered \(j\)-site marginal of a translation-invariant ground state \(\rho\) on the \(L\)-ring. Here are the two procedures. The word "exact" in their definitions refers to an entire marginal.

1. Grow a memory. Take \(A\) to be the last site emitted and \(B\) the next \(n\) sites, in the state \(\rho_{n+1}\). Act on \(B\) by any channel to \(n+s\) sites taking \(\rho_n\) to \(\rho_{n+s}\), with \(n,s\ge1\) and \(n+s\le L\). Read the bond between \(A\) and the first output. In a stationary recursion one emits the first \(s\) sites of the enlarged memory, retaining the last \(n\), and repeats. This includes the channel optimization in the supplied report §9.92 at \(s=1\). It works in either direction with the order of the bond respected.
2. Rebuild an interval. Take two arcs of length \(L-g\), \(g\ge0\), each with marginal \(\rho_{L-g}\). Allow any joint state, even with a shared classical register on which the channels may depend. At a join, the last \(u\ge1\) sites of the first arc and the first \(w\ge1\) of the next are the two buffers. A channel on the buffers outputs \(m=u+g+w\le L/2\) sites with marginal \(\rho_m\), inserting the missing length. Keep the other sites. Read the two bonds to the untouched neighbors. On a \(2L\)-ring the two channels act separately on disjoint buffers, in parallel given the register. This includes the long-arc construction of `_C201_PROOF.md` §2, with its measurement, shared record, marginal correction and recovery. It allows arbitrary quantum correlations between the input arcs. It does not give a channel access to an extra quantum system purifying the discarded gap.

Theorem 1. There is a fixed finite physical dimension \(d_*\) such that for each \(L=4^k\) with \(k\) sufficiently large there is a bond \(h_L\) satisfying \(1/4\le M(h_L)\le1\). These bonds have the following properties with \(c=1/8192\). Put \(e=E_L/L\) for this bond. The bounds hold for every translation-invariant ground state at length \(L\).

* In procedure 1 the read bond has energy at least \(e+c s/L\), at every \(n,s\). The stationary construction therefore costs at least \(c/L\) per site above \(e\). The required density error for the Casimir variant is of order \(1/L^2\).
* In procedure 2 the two read bonds at a join have total energy at least \(2e+c/\sqrt L\), at every allowed \(u,w,g\). With two such joins the energy is at least \(2E_L+2c/\sqrt L\). The desired total excess is of order \(1/L\).
* Nevertheless \(\lvert E_{2L}-2E_L\rvert\le 4/L^3\).

There are two stages to the proof. Sections 2 to 5 give the obstruction for specific pure translation-invariant ground states of a single commuting projector bond. One can stop there if the proposed proof has to work for arbitrary ring states or for an arbitrary ground state. Sections 6 to 8 remove the freedom to choose a better ground state. The perturbation used for this is extremely small and depends on \(L\). No promise of a uniform gap, few terms, small coefficient ratio or conformal infrared is made. The physical sites are never blocked.

Section 9 gives a complementary upper bound by a telescope for the ordinary Petz channel. In particular the power \(1/L\) for the best one-site recursion in the worst case at fixed sufficiently large \(d\) is sharp. Sections 10 and 11 give matching rates in the number of tower scales for a method based on full-window decoupling.

Only elementary finite-dimensional arguments are needed. Channel throughout means a completely positive trace-preserving linear map on matrices. One can use a decomposition \(\mathcal N(X)=\sum_i K_i X K_i^\dagger\), \(\sum_i K_i^\dagger K_i=1\). Indeed, applying complete positivity to the unnormalized outer product of \(\sum_j |jj\rangle\) gives the positive block matrix with blocks \(\mathcal N(|j\rangle\langle k|)\). Decompose it into outer products and take the \(j\)-th block of each vector as \(K_i|j\rangle\). Comparing blocks proves the formula and taking the trace gives the normalization. The map \(V=\sum_i K_i\otimes|i\rangle\) is an isometry. These observations also show that the set of channels between fixed finite systems is compact, since the positive block matrix has fixed partial trace.

## 2. [proved] A local test of entanglement

For two qutrits let \(P_-=(1-F)/2\), \(P_+=(1+F)/2\), with \(F\) the swap. Write
\[
 |D\rangle_{abc}=\frac{1}{\sqrt6}\sum_{i,j,k=0}^2
 \epsilon_{ijk}|ijk\rangle,\qquad
 W|k\rangle=\frac{1}{\sqrt2}\sum_{i,j}\epsilon_{ijk}|ij\rangle .
\]
Then \(W^\dagger W=1\), \(WW^\dagger=P_-\), and \(D\) has one-site marginals \(1/3\) times the identity and two-site marginals \(P_-/3\). Tracing over the second qutrit gives
\[
 \operatorname{tr}_b(W X W^\dagger)
       =\frac{\operatorname{tr}(X)1-X^{\mathsf T}}{2}.
 \tag{1}
\]
This follows by summing \(\epsilon_{ijk}\epsilon_{i'jk'}\) over \(j\). In particular the partial trace is injective on operators supported on the alternating subspace. The same assertion with a spectator system follows by applying (1) to each matrix entry of the spectator.

On a state supported on \(P_-^{bc}\),
\[
 \langle P_+^{ab}\rangle=\frac34\big(1-\langle D|\rho_{abc}|D\rangle\big).
 \tag{2}
\]
In fact the alternating projector on three qutrits is
\((1-F_{ab}-F_{bc}-F_{ac}+F_{ab}F_{bc}+F_{bc}F_{ab})/6\).
It projects onto the one-dimensional space of alternating tensors. Compress to \(F_{bc}=-1\), where \(F_{ac}=F_{bc}F_{ab}F_{bc}\) has the same compression as \(F_{ab}\). This gives (2). If \(c\) is encoded isometrically, decode on its image first.

A vector of Schmidt rank at most two across \(a\,|\,bc\) has squared overlap with \(D\) at most \(2/3\) times its squared norm. Project \(D\) onto the at most two-dimensional support on \(a\) to see this. The same bound holds for mixtures of such vectors. A channel or a selected measurement outcome on the second side preserves this mixture property, by applying each Kraus operator separately. In particular \(P_-/3\) on \(ab\) has this property by its decomposition with \(W\). If the output on \(bc\) has alternating support, (2) forces energy at least \(1/4\) per unit of this mass. We will repeatedly use that every positive summand of a state has support in that state's support. This follows by testing kernel vectors.

We need one further local fact for the case of quantum-correlated arcs. Let \(a,b\) have alternating support. A channel has access to \(b\) and a helper \(J\), with one of the following restrictions.

* \(J\) has dimension at most two.
* \(J\) is a qutrit with alternating support jointly with an inaccessible qutrit \(K\).

Fixed additional systems in a product with \(abJ\) may always be prepared by the channel. In the second case the alternating-support restriction is on the actual joint state before the channel. There is a number \(\eta>0\), common to both cases, such that the channel cannot produce on \(a\) and its outputs a state of fidelity squared greater than \(1-\eta\) with \(D\) on \(a\) and two designated output qutrits. The channel may decode an encoding and discard junk. No postselection is allowed in this assertion.

Here is a quantitative proof. Purify the input, putting everything except \(abJ\) into \(Z\), including \(K\) when present. Let
\[
    X=(W^\dagger\otimes1_Z)\rho_{abZ}(W\otimes1_Z).
\]
By (1), after subtracting the product with \(\rho_Z\) on the two sides, the remaining terms differ by a partial transpose and a factor \(-1/2\). Partial transpose just permutes entries for the Hilbert-Schmidt norm. Consequently
\[
 \left\|\rho_{aZ}-\tfrac13 1_a\otimes\rho_Z\right\|_{\rm HS}^2
 =\tfrac14\left\|X-\tfrac13 1\otimes\rho_Z\right\|_{\rm HS}^2
 =\tfrac14\left(\operatorname{tr}\rho_J^2
                       -\tfrac13\operatorname{tr}\rho_Z^2\right)
 \ \ge\ \tfrac1{24}.
 \tag{3}
\]
The second equality uses the equality of the nonzero eigenvalues on the two sides of a pure bipartition, by singular value decomposition across \(abZ\,|\,J\). For the inequality, in the first case \(\operatorname{tr}\rho_J^2\ge1/2\), while \(\operatorname{tr}\rho_Z^2\le1\). In the second case \(\operatorname{tr}\rho_J^2\ge1/3\) and \(\operatorname{tr}\rho_Z^2\le1/2\). Indeed a product vector across that bipartition has squared projection onto the \(JK\) alternating subspace at most \(1/2\), since this weight is \((1-\operatorname{tr}\sigma_J\sigma_K)/2\) on the reduced product. Its squared overlap with the input purification is therefore at most \(1/2\). In particular the largest squared Schmidt coefficient is at most \(1/2\), giving the purity bound.

If the target overlap on output is \(1-x>0\), project the isometric output vector onto \(D\) on the designated triple and normalize. The new vector factors into \(D\) and the rest. The trace norm between the two pure densities is \(2\sqrt x\), by diagonalizing the difference on their two-dimensional span. Tracing down to \(aZ\) can only decrease this norm (split a Hermitian difference into positive and negative parts). Thus the unchanged \(\rho_{aZ}\) lies within \(2\sqrt x\) in Hilbert-Schmidt norm of a state \(1_a/3\otimes\sigma_Z\). The closest point among all matrices of this product form is the one with \(\sigma_Z=\rho_Z\), by orthogonal projection. Equation (3) gives \(4x\ge1/24\). Zero target overlap needs no estimate. We may take
\[
             \eta=1/96,\qquad \kappa=\min(1/4,3\eta/4)=1/128.
 \tag{4}
\]

## 3. [proved] One bond and a family of its ground states

Take \(R=2^k\), \(L=R^2\), \(R\ge16\). Sites are numbered modulo \(L\). The first construction uses the following tracks on every site.

* Three registers \(a,b,c\) with a blank and three active levels each. Two of the active levels can hold a qubit.
* A six-valued classical label \(t\), and two binary flags.

This gives \(d_0=4^3\cdot6\cdot 4=1536\). Registers specified as classical have a fixed orthonormal basis. Coherent sums of words in that basis are allowed. The six labels are the two orientations of each of three choices called wide, narrow and sparse. The bond \(h^0\) checks equality of the two labels. If unequal it is the identity. If equal, it acts on \(a_i,b_{i+1}\), giving zero on two blanks, one on a blank and an active register in either order, and \(P_+\) on two active qutrits. Everything else is a spectator. This is a projection. All the translates commute because adjacent terms share only diagonal label tests. Its minimum energy on every ring is zero, for example with constant label and all registers blank.

We describe a superposition of product states of disjoint triples, the two flags distinguishing the required placements. The squared coefficient of each of the four oriented wide and narrow choices is \(1/8\), and that of each of the two sparse choices is \(1/4\). Inside a choice use equal positive amplitudes over the parameters specified below. The label is constant around the ring.

For the forward wide choice take
\[
 q\in\{2,\ldots,L/2+1\},\qquad r=q .
\]
For the forward narrow choice take \(q\in\{2,\ldots,2R+1\}\), again \(r=q\). Put \(D\) on
\[
                (a_i,b_{i+1},c_{i+r})\quad\text{for every }i.
 \tag{5}
\]
These are disjoint tensor factors, even when multiple factors use different registers of one site. The reverse choices reflect sites by \(j\mapsto1-j\) and interchange \(a,b\). Choose the overall phase so the product is still in the convention (5), now with \(r=L+1-q\). Call all four choices dense.

Here is the flag word. Set \(p\) to half the largest power of two at most \(q\). Place a delimiter every \(p\) sites in the first flag, and in each period store the integer \(q-2p\) on the second flag, in binary starting at the delimiter in the chosen direction, least significant bit first. The integer is less than \(2p\le 2^p\) for these powers of two, including \(p=1,2\). Use all \(p\) translates of the word in equal superposition. The period divides \(L\). Any interval of length at least \(2p\) in that word reveals two consecutive delimiters, their separation, the full bit string and its phase. No word of a different period with these rules can have the same substring on that interval. In particular
\[
             2p\le \min(r,L+1-r).
 \tag{6}
\]
At \(q=L/2+1\), the left side is \(L/2\), so the extra endpoint poses no problem.

For the forward sparse choice set \(T=4R\), a divisor of \(L\). Choose one residue \(z\bmod T\), using all \(T\) residues in the sum. For \(i=z\bmod T\) put the first two legs of \(D\) on \(a_i,b_{i+1}\), and encode the third leg in \(c_{i+R},c_{i+2R}\) by
\[
                   |0\rangle,|1\rangle,|2\rangle
              \longmapsto |00\rangle,|01\rangle,|10\rangle .
 \tag{7}
\]
All other registers \(a,b,c\) are blank. Mark the active starts \(i\) by the first flag and leave the second zero. Reflect and interchange \(a,b\) for the reverse sparse choice, reflecting the flags with the sites. Thus an interval of length \(T\) recognizes the sparse phase. No site carries two of the separated shares of (7).

Distinct words in the sum have orthogonal labels or flags. The state is normalized and translation invariant. The bond annihilates every summand, including on the wrapping bond. We use the following weight facts. For each distance \(2\le r\le L-1\) the combined weight of dense words with that distance is at least \(1/(4L)\). For either direction, each distance \(2\le q\le 2R\) measured in that direction has weight at least \(1/(16R)\) from the narrow choice alone. A specified bond is an active sparse start in the forward choice with weight \(1/(4T)=1/(16R)\). The same holds after reflection. These counts sum over flag phases.

For the ground-state selection in §6 we need the following version with additional registers. For each fixed origin, use one definite delimiter phase anchored at that origin in each dense choice, retaining the weights of the distances. Keep the uniform sparse phases. Tensor each word with arbitrary sitewise product ancillas determined by the word and the origin. Require a separate classical origin word, on which every interval of length \(L/2\) distinguishes all the origins. Allow arbitrary mixtures and coherent superpositions over origins of the resulting normalized states. Distinct origins are orthogonal. The dense product of triples is independent of the origin at fixed label and distance. A concrete implementation is given in §6. All comparisons concern the physical bond on the enlarged site, acting trivially on these extra systems in the final state.

Two uses of the flags merit care.

1. When a marginal contains a word on enough flag sites to recognize a specified label and placement, one can measure its diagonal flag event. The conditional state then has all the indicated support constraints of that word on triples inside the marginal. This follows by projecting the full state first and tracing. For instance any surviving dense terms with that \(r\) have the same triple factors. The trace of the event is the combined weight, since the global summands are orthogonal and are individually accepted or rejected.
2. When an interval is traced out and contains enough flags to recognize one word, cross terms between that word and all differently recognized words vanish. In the decorated version, even if different origins remain coherent at a fixed dense \(r\), the dense triple factors pull out. These statements do not presume that a short interval recognizes all long periods.

## 4. [proved] The memory cost

Use \(A=0\), \(B=1,\ldots,n\) and put \(j=n+s\). First suppose \(j\le L-1\). On the enlarged output measure the dense flag events with distance \(2\le r\le j\). They are identifiable by (6). On such an event \(b_1,c_r\) are in the alternating subspace, by (5) and the exact output marginal. The total required mass is
\[
                  \sum_{2\le r\le j} d_r ,
 \tag{8}
\]
where \(d_r\) is the combined dense weight at \(r\). Measuring flags in this argument preserves the expectation of \(h^0\).

On the input keep the label and \(a_0\) at site zero and the whole memory, tracing out the other registers at site zero. For dense \(r>n\), the traced flags occupy a contiguous interval of length \(L-n\ge L+1-r\), including the flags at zero. By (6) these components separate as a positive mixture from the others. The missing \(c_r\) leaves \(a_0,b_1\) in \(P_-/3\) independent of the other retained systems at that placement. Hence each of these inputs is a mixture of Schmidt ranks at most two across \(a_0\) versus the memory. Neither the channel nor the output flag test can increase this bound. Sparse inputs giving a dense output have mismatched labels and cost one. We may split the input by its label at zero since the bond is diagonal in it.

Only the dense input weight \(\sum_{2\le r\le n}d_r\) escapes these two charges. Even if it all goes to (8), positivity of the summands and (2) give
\[
 \operatorname{tr} h^0 \rho_{\rm read}
 \ \ge\ \tfrac14\sum_{n<r\le j}d_r
 \ \ge\ \frac{s}{16L}.
 \tag{9}
\]
This argument does not require the channel to preserve flags on individual inputs. It can reassign the entire available mass.

If \(j=L\), a dense output of any distance contains the full pure triple \((a_L,b_1,c_r)\). Conditional on the recognized word, the triple is independent of the external site, since an extension of a pure state is a product. Thus the active \(b_1\) is maximally mixed and independent of \(a_0\) there. The bond costs at least \(2/3\) on the dense half of the weight, including mismatches. This is more than (9) requires. The reflection of the argument proves the same bound for the other direction.

To see the stationary energy count, start with memory \(\rho_n\), grow, then emit the first \(s\) sites. There are \(s-1\) internal bonds of energy \(e\) in each emitted block. Its last site together with the retained memory has state \(\rho_{n+1}\), even if correlated with earlier outputs. The next step therefore reads the bond just bounded. Later trace-preserving steps leave already emitted sites unchanged in the marginal. Boundary effects vanish on dividing the energy by the total length. In particular allowing different prescribed step sizes at successive times with the same memory length does not save a power of \(L\).

## 5. [proved] Two buffers and arbitrary correlations between arcs

Number the join by the positions in the output. The untouched endpoints are \(0,m+1\), the left buffer is \(1,\ldots,u\), and the right one is \(u+g+1,\ldots,m\). In the original left ring the gap removed after the left buffer occupies \(u+1,\ldots,u+g\). Thus the left arc includes the original positions \(u+g+1,\ldots,L-1,0,1,\ldots,u\). The right arc starts at \(u+g+1\) on its own ring.

For the expected cost of this join, trace out the other output. Given the classical register the other channel preserves trace, so it can be omitted. On each input arc measure the labels and flags on the \(L-m\) sites outside both buffers of that arc, and any classical origin word there. This includes measurements at the untouched endpoint, but only in registers commuting with the read bond. It never measures a buffer. These observations can be used to decompose the expectation, without granting any control of the untouched endpoints to the channel. Since \(L-m\ge L/2\), all placements are distinguished. Each arc with its own placement fixed has the marginal of the specified product of triples, restricted to the arc, with the indicated ancillary product state. Further conditioning on the other arc's observation and the classical register gives positive summands of this marginal. In particular any full pure triple in the arc remains a pure factor independent of all other systems in every such summand. A specified subspace support also persists.

### 5.1. A charge from beyond the gap

Test dense flags on the \(m\)-site output as in (8). In the left input arc, whenever \(r>u+g\), the entire triple \(a_0,b_1,c_r\) belongs to that arc, with \(c_r\) outside the available left buffer. This is the crucial difference between a site beyond the gap and one inside it. No correlation with the second arc or the record can supply information from this pure factor. Tracing \(c_r\) gives the Schmidt-rank-two mixture of §2. Thus even allowing all left dense inputs with \(r\le u+g\) to pass for free, the left bond costs at least
\[
          \frac14\sum_{u+g<r\le m} d_r \ \ge\ \frac{w}{16L}.
 \tag{10}
\]
Reflecting, using the dense distances measured from the right, gives \(u/(16L)\) on the right bond. If \(m<2R\), the narrow weights in the left estimate give at least \(w/(64R)\). If \(\max(u,w)\ge R/4\), the wide weights on the appropriate side give at least \(1/(64R)\). It remains to handle
\[
                 m\ge 2R,\qquad 1\le u,w<R/4 .
 \tag{11}
\]
Here the gap can hold the third leg and many other systems. For dense triples a measurement on them might transfer that leg to the buffer. One cannot extend (10) by counting every \(r>u\) as missing.

### 5.2. A charge for a large gap and two short buffers

Condition on the left arc's forward sparse label and an active start at zero. The total weight is \(1/(16R)\). Within the left buffer the only nontrivial quantum system is \(b_1\), and \(a_0,b_1\) have alternating support. Indeed the first encoded share is \(R\) sites away and other starts are \(4R\) apart. The ancillas and basis flags are fixed. In particular the buffer cannot contain a second pair that a measurement of the gap could use to send a qutrit to the channel.

The required output has a uniform label across the rebuilt interval in every positive component after measuring that label. If the opposite arc's label differs, at least one of the connecting bonds costs one. Suppose therefore the opposite arc also has the forward sparse label. Condition on its phase as described above. Its short buffer can supply at most the helpers of §2, for the following reasons.

* An isolated encoded share is only a qubit. It is separated from all other shares and all active pairs by at least \(R-1\) sites.
* If the buffer contains an active \(a_i\), its partner \(b_{i+1}\) and both encoded shares lie in the same right arc. In fact \(w+2R+1\le L-g\) by (11) and \(m\le L/2\). This pure factor is independent of the left input, even if some of its legs are outside the buffer. Its part in the buffer can be prepared locally.
* The remaining possible nonblank pair register is a \(b_i\) at the very start of the right arc with its partner outside the arc. Both encoded shares are farther into that arc, outside the buffer. Decoding them gives an inaccessible \(K\) with \(b_i K\) supported on \(P_-\). This is the second helper case. The blank buffer needs no helper.

There is no simultaneous supply of two of these resources at \(w<R/4\). The list also explains why counting only the bare dimension of the buffer would give a poor estimate.

For a left bond to avoid a label or activity mismatch, the output must have the forward sparse label and \(b_1\) active. In that output block the exact marginal forces alternating support of \(b_1\) with the third leg decoded from sites \(R,2R\), since both sites are present by (11). This support statement follows by the activity test on \(b_1\) itself, which selects the unique forward sparse phase with start at zero. On every other label or activity outcome the left bond costs one.

Apply the channel followed by the label and activity test, retaining the designated two decoded qutrits on success and preparing fixed qutrits on failure. This composite map preserves trace. Its overlap with \(D\) is at most \(1-\eta\) by §2. If the success weight is \(p\) and the unnormalized overlap there is \(f\), (2) gives cost at least
\[
              (1-p)+\tfrac34(p-f)\ \ge\ \tfrac34(1-f)
                         \ \ge\ 3\eta/4.
\]
In particular selecting only a favorable helper outcome cannot evade the estimate. Summing over the left active weight and using (10) in the other regimes gives
\[
       \langle h^0_{\rm left}+h^0_{\rm right}\rangle
                       \ \ge\ \frac{\kappa}{16R}.
 \tag{12}
\]
This proves the claimed obstruction for the specified ground states of \(h^0\). It concerns the energy at the two connecting bonds even though all interior bonds have their original energy. The hypothesis that the entire rebuilt marginal is exact is used to force support on non-neighboring registers. Demanding the right interior energies alone does not force it.

## 6. [proved] Selecting the obstructing outputs by a weak bond

The degeneracy of \(h^0\) matters. One could choose an all-blank ground state instead of the one in §3. I give a selection argument using a finite tape alphabet. It costs a large, fixed on-site dimension. Its only purpose is to make the obstruction apply regardless of the choice of ground state. This section gives the local rules in some detail to avoid assuming a simulation or gap theorem.

### 6.1. A static origin

Add a marker symbol and one spinor qubit per site. The marker will also be the left boundary of a tape. On each bond penalize the singlet of the two qubits in a rotated frame, by the projector
\[
 (1\otimes U)|s\rangle\langle s|(1\otimes U^\dagger),\qquad
 |s\rangle=(|01\rangle-|10\rangle)/\sqrt2,\qquad
 U=\begin{pmatrix}\cos(\pi/L)&-\sin(\pi/L)\\
                   \sin(\pi/L)&\cos(\pi/L)\end{pmatrix}.
\]
At every marked site pin the qubit to \(|0\rangle\) by the complementary projector. These terms never change a marker. At zero energy a pinned qubit is a pure factor. If the left qubit of a bond is pure \(|v\rangle\), the zero singlet condition forces the next qubit to be \(U|v\rangle\) up to phase. This follows by rotating the latter back and contracting the singlet with \(\langle v|\), which leaves the one-dimensional orthogonal complement of \(v\). Induction forces a product. The first return of the pinned ray is at \(L\), since \(\sin(j\pi/L)\ne0\) for \(0<j<L\). A single marker works. Two or more on the \(L\)-ring give strictly positive minimum energy in that marker sector. No lower bound uniform in length is needed. The unmarked sector will be disfavored by a small negative energy per marker.

### 6.2. The tape calculation to be selected

The marker site has address zero. The other sites in order have addresses \(1,\ldots,L-1\). We use a deterministic classical controller with a finite state and a tape of \(L-1\) cells, and unitary gates on quantum tracks, including those at address zero. It halts at the desired output. The next classical instruction never depends on a quantum value. Controlled gates do act coherently on quantum values. Here is a construction of the calculation, including how it fits the tape.

* The controller measures the length by a sweep counting the nonmarker cells and adding one, in classical binary arithmetic. It gets \(k\) by counting divisions of \(L\) by four. Only the promised sequence of lengths is used. On a work track write the classical origin word consisting of four distinct nonzero symbols at \(jL/4\), \(0\le j<4\), zero elsewhere. Every interval of length \(L/2\) then identifies the origin. This word is maintained through the halt. It is independent of the quantum computation.
* On initially blank quantum tracks prepare a seed label in the six amplitudes of §3 by a fixed unitary with that first column. Conditional on each label, apply Hadamards on a binary seed of the appropriate number of bits, \(\log_2(L/2)\), \(\log_2(2R)\) or \(\log_2(4R)\). These are integers. Use disjoint bit fields, leaving unused fields zero. Interpret the integer as \(q-2\) or the residue of the sparse starts. Leave the seed in the output. For fixed placement and origin it is a definite product of basis states.
* Loop classically over the six labels and all their seed values. For each test of equality to the current label and value, apply the following gates controlled on that equality. Write the uniform label on the sites and the two flag tracks of §3, anchoring the dense delimiter at zero. For reverse words use the reflected prescription in the marker coordinates. For each dense start or each active sparse start in this branch, apply a fixed unitary taking the blank registers to \(D\) or the encoded \(D\) of (7) on the indicated three or four registers, with the reflected order when needed. Such a unitary exists by completing the specified normalized vector to an orthonormal basis. Take a fixed choice for each of the finitely many types. The supports of these preparations within one branch are disjoint. Other branches have zero control. All unneeded payload registers remain blank.
* A final sweep sets an activation bit from zero to one at all sites, after the quantum operations. The controller enters a halt state without further change to the quantum registers.

For clarity, all the loops here can be implemented by one finite transition table independent of \(L\). The addresses, seed lengths and loop indices need only a fixed number of binary counters of \(O(\log L)\) bits each. A counter can use one bit track along the tape, least significant bit at cell one. Addition with carry and comparison by a sweep with a borrow bit give increments, subtraction and tests. Doubling and halving use one-cell shifts of bits. Repeated addition or subtraction suffices for products and remainders used for the placements. To count the length or to locate a given address while updating a counter, keep a movable cursor on a separate symbol track. Move it one cell, return to the counter, update, then sweep back to the cursor. End tests see the marker on either end. Thus no step requires a site-dependent control rule. A fixed number of loop counters, cursors and finite return states suffices. There is no bound required on the time.

The coherent equality test can use one work bit for each successive prefix of the seed. Compute the first test into a zero bit and each next prefix by a doubly controlled bit flip using the preceding prefix and the next tested bit, with basis permutations for tests against zero. Reverse these steps after the controlled gates. There are \(O(\log L)\) bits, which fit with a fixed number of tracks. Each elementary gate uses a bounded number of registers of bounded dimensions. To act on distant registers one at a time, swap a selected register along an empty track of the same dimension into a work slot next to cell one, use as many parallel slots as the largest gate needs, and undo the swaps in reverse order. Address zero is reached from cell one. This only uses one-site and neighboring-site gates and a fixed number of tracks. The seed and these work tracks count in the site dimension. This describes a deterministic finite program with no nonuniform list of gates in the local alphabet. The word left by the classical controller, including the halt position, is deterministic at fixed marker. The only branch-dependent work at halt is in specified product basis states. The output is of the decorated form in §3.

### 6.3. A nearest-neighbor Hamiltonian for the computation

The local rules below rule out unwanted histories even when several instructions lead to the same classical configuration.

Use a position alphabet consisting of a marker \(\#\), symbols \(l,r\), and head states \(H_q\) for a finite set of controls \(q\). With one marker enforce the word
\[
                         \#\, l^* H_q r^*
\]
around the ring by penalizing every pair except
\(\# l,\# H,l l,l H,H r,H\#,r r,r\#\). The tape symbol tracks do not change this test. The permitted pairs force a single head between successive markers. The head can move right by \((H_q,r)\to(l,H_{q'})\), left by \((l,H_q)\to(H_{q'},r)\), or stay. The marker never moves. A step examines one pair containing the head, can change its classical tape symbols and applies a unitary on its quantum registers. A bit in the old control specifies which neighbor to examine. Reading both neighbors if needed uses separate steps. Tests at the marker leave the head on the tape. Blank checking, initialization, end tests and the final halt fit these moves. Extra finite states implement single-site operations by using the identity on the other site. Duplicate controls by an arrival bit specifying which side of the new head was the other site of the transition pair, including for stays. This last bit is important. Every possible predecessor of a given noninitial head configuration must act on the same pair.

Use a special start head at cell one, enforced by a left-neighbor marker test, with no incoming transition. Begin with a checking pass from left to right. No quantum registers or tape symbols change on this pass. Enforce blank classical work, blank quantum inputs and zero activation by local penalties when the checker visits a cell, including the marker's classical and quantum work registers by the initial pair. The spinor qubits are separate and never checked by the program. One can take a distinct first state, then a right-moving checking state reached only from the first or from the preceding checking position, then an end state. Use a distinct state after the first check if necessary to distinguish arrival tags. A check at the next position leaves the tape unchanged. In particular every checking configuration on a path from a legal start has just that predecessor on the checking pass. This can also be implemented with a second initialization head symbol allowed only immediately after the marker, and a checking symbol excluded there by a marker test. No later instruction enters the checking states. Test failures are positive penalties, never early halts.

Fix \(t>1\) as a bias parameter, unrelated to the label in §3. For each possible nonstart target pair pattern \(y\) of the classical tracks, with its head indicating that pair by the arrival bit, list the source patterns \(x\) whose deterministic instruction on that pair has target \(y\). Let \(U_x\) be the corresponding two-site unitary. Add the positive local term \(B_y^\dagger B_y\) with row
\[
              B_y=\langle y|\otimes1
                     -t\sum_{x\longrightarrow y}\langle x|\otimes U_x .
 \tag{13}
\]
An empty sum pins the nonstart amplitude to zero. Use these rules only with one head in the pattern, and no change to the marker pattern. There is no target row for the start. Incorrect positions or malformed grammar have zero amplitude by diagonal penalties. On globally legal configurations the row equations are the following. With \(\psi_y\) now the quantum coefficient of a whole classical configuration,
\[
                       \psi_y=t\sum_{x\to y} U_x\psi_x
                       \quad(y\text{ nonstart}).
 \tag{14}
\]
Indeed all other classical sites are held fixed by the row, and the arrival bit makes the entire sum local. The same source is never sent to two targets. Moves out of a legal configuration on the intended path keep the grammar legal. Thus a row with an illegal global target cannot receive a nonzero contribution from the intended path. One may enforce additional checks by diagonal penalties without dropping their configurations from (14).

To verify the kernel, first impose the grammar and rows. On the finite set of grammar words with that marker the forward graph has outdegree at most one, with unitary edge labels. The amplitudes for given start inputs are unique if they exist. In the difference of two solutions all sources vanish. Repeated removal of vertices with no remaining predecessors forces zero on every tree. The remaining cycles have no other nonzero incoming contributions, and going around a cycle of length \(p\) gives \(\psi=t^p V\psi\) for a unitary \(V\), forcing zero. This also follows by following a predecessor indefinitely in the finite graph. Outdegree at most one forbids a cycle from feeding another vertex. The check pass transports each start tape unchanged up to scalar powers of \(t\), so the blank penalties leave just one start vector up to scalar. In particular a nonblank input cannot cancel a blank one at a later merge on the checking pass.

The correct deterministic computation halts, hence never revisits a classical configuration. Its history, with coefficient \(t^j\) times the ideal quantum state after step \(j\), satisfies every row, including at merges whose other inputs have zero amplitude. It satisfies all checks. It therefore spans the common kernel at this marker. Normalizing the history for fixed length and letting \(t\to\infty\) gives the terminal vector in norm. This follows by dividing the squared norm \(\sum_{j=0}^{J}t^{2j}\) by \(t^{2J}\), where \(J\) is the halting time. All row coefficients are finite at each chosen \(t\).

### 6.4. Strengths, dimension and the ground space

Let \(P\) be \(h^0\) enabled when both sites have activation one, and zero otherwise. The history has zero energy for every translate of \(P\). Before the last sweep it is disabled. During and after that sweep every enabled bond sees the finished payload. The activation test is diagonal. Superpositions over times cause no problem because each component is annihilated separately.

Let \(Q_L(t)\) denote the positive sum of the spinor, grammar, check and row terms on the ring of length \(L\). Its bond \(q_L(t)\) is the sum of the local rules on one oriented pair, with one-site terms placed on the left. The only negative term used for selection is a reward per marker. Let \(\delta_L>0\) be the minimum over marker patterns with at least two markers of the lowest eigenvalue of the spinor terms, positive by §6.1 and finiteness. Set \(\epsilon_L=\delta_L/(2L)\). Then
\[
 h_L=P+\lambda_L\big(q_L(t)-\epsilon_L\,|\#\rangle\langle\#|\otimes1\big),
 \qquad
 0<\lambda_L\le\frac{L^{-4}}{1+\|q_L(t)\|+\epsilon_L}.
 \tag{15}
\]
Here and below the marker projection includes identities on the other tracks. All terms preserve the marker pattern. The no-marker energy is nonnegative. Two or more markers cost at least \(\lambda_L\delta_L/2\). A single marker gives energy \(-\lambda_L\epsilon_L\), attained by the spinor product and history just constructed. Positivity of all terms before the reward proves that these translated histories span the entire ground space. In particular the momentum-zero sum is an available translation-invariant pure ground state. We will allow any ground-space density matrix invariant under translation.

To count the physical states, take a fixed implementation of the finite controller above with \(N_H\) head states including side tags, classical work alphabet \(\Gamma\) including all cursor, counter and origin tracks, and quantum work tracks of dimensions \(d_1,\ldots,d_b\) including seed and transport slots. Include unused values also at the marker. Then the single physical dimension is
\[
          d_* = 1536\cdot 2\cdot 2
                      \cdot(3+N_H)\,|\Gamma|\prod_{\alpha=1}^b d_\alpha .
 \tag{16}
\]
The two factors of two are the activation bit and spinor qubit. The three extra position symbols are \(\#,l,r\). The existence argument does not minimize or numerically enumerate this compiler-dependent integer. The controller, number of counters and slots, alphabet and program are fixed once and for all. Longer bit strings use more cells. The label and flag tracks, even on sites not using them, remain included. There are \(L\) physical sites, one marker among them. In particular the selected version is not a claim at \(d=1536\).

The projector \(P\) has \(M(P)=1/2\). The spread gives the upper bound. Evaluate a gauge representative on identical-site product vectors, on which every telescoping term vanishes. An all-blank choice and an active choice with identical qutrits on \(a,b\), uniform label and activation one, give expectations differing by one. For (15), \(\|h_L-P\|\le L^{-4}\). The same pair of tests gives \(M(h_L)\ge1/2-L^{-4}\), and the ungauged spread gives \(M(h_L)\le1/2+L^{-4}\). Every ring ground energy of the projector alone is zero, so at any length \(N\) the energy for the fixed bond (15) lies between \(-NL^{-4}\) and \(NL^{-4}\) by the variational principle. In particular
\[
                   |E_{2L}-2E_L|\le 4L^{-3}.
 \tag{17}
\]
This estimate does not require that a length-\(2L\) tape execute the same program as a length-\(L\) tape.

There is an independent obstruction to turning this selector into a disproof by increasing its strength. Keep the specified reward and allow any positive multiplier \(\lambda_L\) in (15). The short-ring selection and ground energy are unchanged apart from the factor \(\lambda_L\). On the doubled ring put symbol \(l\) everywhere, disable activation and use an eigenvector of \(U\) on every spinor. No head row or marker test acts, the pair \(l l\) is legal and the rotated singlet costs zero. Thus \(E_{2L}\le0\). Furthermore \(M(h_L)\ge\lambda_L/2\). Keep these nonspinor registers fixed and test the bond on the rotated singlet and on the rotated maximally entangled triplet \((1\otimes U)(|01\rangle+|10\rangle)/\sqrt2\). The spinor one-site densities of both tests are maximally mixed, the gauge expectations cancel and the two energies differ by \(\lambda_L\). Finally \(\delta_L\le\sin^2(\pi/L)\). Pin adjacent sites 0 and 1, and use \(U^{j-1}|0\rangle\) at sites \(j=1,\ldots,L-1\), with \(|0\rangle\) at zero. Only the bonds touching zero cost energy, each \(\sin^2(\pi/L)/2\) by the squared singlet overlap. Consequently, for this same choice of reward at every multiplier,
\[
       L(E_{2L}-2E_L)/M(h_L)\le 4 L\epsilon_L
                  =2\delta_L\le 2\sin^2(\pi/L).
\]

## 7. [proved] Passing from the terminal states to finite parameters

The counting argument does not assume continuity of an optimizing channel in the state. The claim needed here is one-sided. Fix \(L\) first. The dimension is finite, and the family of allowed integer choices in Theorem 1 is finite.

Consider a sequence \(t\to\infty\). In the orthonormal basis of one-marker histories the matrix of a ground state belongs to the compact set of \(L\)-dimensional density matrices. Pass to a convergent subsequence of these matrices. By norm convergence of the histories the limiting physical state is supported on the decorated terminal states in §3. Translation invariance passes to the limit. The labels, activation, work and position registers at a known origin and placement are product basis states except for the specified triples. The spinors are a product too. This verifies the auxiliary-system condition used in §§4 and 5. In §4, even if the trace does not resolve the origin it resolves every missing dense placement up to identical triple factors. In §5 the longer untouched interval resolves the origin itself. At the terminal state the activation bits of the read sites and of the input and output marginals are one.

For procedure 1, compactness of channels gives a limiting feasible channel because the marginal equality and the read expectation are continuous in the state and the channel. For procedure 2 one can keep the two input arc marginals and the entire local output including both untouched endpoints as a finite tuple of matrices. With a fixed classical record value this tuple is the continuous image of a joint arc state and a channel. With a shared classical register the attainable set of tuples is the convex hull of this compact image. It is compact. In a real vector space of dimension \(b'\), a convex combination with more than \(b'+1\) entries admits an affine dependence. Subtract a multiple of it from the weights until a weight reaches zero and iterate. Thus the hull is the continuous image of at most \(b'+1\) copies of the compact set times a compact simplex. Limits of mixtures are included. We only need a necessary local condition at one join, so ignoring constraints from the other channel here is valid. The same argument allows conditioning at either join. All the required marginal equalities pass to the limit.

Consequently for each sufficiently large fixed \(L\) one can choose a finite \(t=t_L\) such that the lower bounds for the projector \(P\) are at least \(s/(32L)\) and \(\kappa/(32R)\), respectively, for every allowed choice. Otherwise a subsequence with a fixed choice violating one of these bounds would give a violation of (9) or (12) in the limit. One specification is to take the first integer \(t\ge2\) for which these weaker projector bounds hold on the ground space described in §6.4. This is an existence construction. No numerical size estimate for \(t_L\) is used.

Use any positive \(\lambda_L\) satisfying (15) at that \(t_L\). Replacing \(P\) by \(h_L\) and subtracting \(e\) loses at most \(2L^{-4}\) per read bond, by the norm estimate and \(|e|\le L^{-4}\). For large enough \(k\), \(c=\kappa/64\) works in both conclusions. Every other bond in procedure 2 lies either in an untouched arc segment or inside the exact restored marginal. The energy is \(e\) on those bonds. Counting per arc gives \((L-m-1)+(m-1)+2=L\). This finishes Theorem 1.

## 8. [proved] Two checks on the strength of the obstruction

First, the zero-error requirement in procedure 2 can be relaxed in one particular way. At the terminal states a sufficiently small trace error of order \(1/R\) on the rebuilt interval still leaves a positive multiple of the obstruction. Here is a bound that avoids assuming a full-rank marginal.

Let \(z=\frac12\|\sigma_m-\rho_m\|_1\) for the actual rebuilt marginal. For any effect \(0\le F\le1\), the difference of its expectations is at most \(z\), by splitting the traceless difference into its positive and negative parts. In the dense test measure the recognized flag events, also checking the output activation at the read edge if that track is used. On each event project onto the required alternating \(bc\) subspace with both registers active. Write \(G\) for the sum of these orthogonal accepted projections. The total measured event mass differs from its prescribed value by at most \(z\). The mass inside the events but outside \(G\) is at most \(z\). In using (2) the off-diagonal matrix elements between the good and bad subspaces require care. For any orthogonal projector \(G\), \(0\le H\le1\), and state \(\xi\), one has
\[
 \operatorname{tr} H\xi \ \ge\
 \tfrac12\operatorname{tr} H G\xi G
       -\operatorname{tr}(1-G)\xi .
 \tag{18}
\]
Indeed apply \(\|x+y\|^2\ge\|x\|^2/2-\|y\|^2\) to the two pieces of \(\sqrt H\sqrt\xi\) cut by \(G\) on the inner index. This applies to subnormalized states as well.

For the dense events use (18) only within the tested blocks. The good projection is local to the output side of the Schmidt cut. Its total charged mass is at least the old difference of weights minus \(2z\). The uncharged input still has at most the same total weight. Thus (10) and its narrow analogue hold with half the previous right side minus \(2z\). This also works for the one-ended test (9) when \(j<L\).

For the sparse case, call an output block valid if both activation bits are on, the label is uniform and, when the label is forward sparse and \(b_1\) is active, the encoded alternating support test passes. These tests commute with each other. The failed weight is at most \(z\) in total. Within the conditioned left active mass, mismatched labels or blank \(b_1\) still cost one on valid blocks. When both arcs have the proper label, include the support test in the successful decoding of §5.2. The overlap \(f\) on success remains bounded by \((1-\eta)\) times the initial mass of that case, since the test and replacement on all failures make a trace-preserving map. If a mass \(b_{\rm bad}\) is invalid, the energy of the valid projection is therefore at least \(3\eta/4\) times that initial mass minus \(b_{\rm bad}\). The same weaker bound holds for an opposite label mismatch. Applying (18) with \(H\) the sum of the two bond projectors divided by two, and summing over the input records, gives a bound on the sum of the two bond energies of at least half the right side of (12) minus \(3z\) in the sparse regime. The inequality is also valid for the unadorned \(h^0\) with no activation tests. This is a terminal-state statement about the two connecting energies. It explains why permitting an error \(O(1/L)\) in the entire rebuilt interval does not by itself remove this obstruction. Nothing here charges an error in a long-range observable if the rebuilt interval is allowed to change freely.

Second, the conclusion would be false with only the original mean energy required in the interior in place of the prescribed marginal. For instance for an undecorated forward dense product of triples at a given distance, a zero-energy join can keep the two boundary pairs of qutrits with their original partners, discard all the \(c\) registers in the buffers, and fill the new internal pairs with \(P_-/3\). The uniform label can be read locally and copied, and the active ends lie in different buffers. No energy term checks the remote third leg. The same prescription works for the full undecorated state with equal buffer and arc labels conditioned on a shared record of the label. One keeps the two boundary \(b_1,a_m\) registers, including any blanks, and fills internal bonds with allowed pairs. Labels are constant on the arc, so taking the shared record does not change a long arc marginal when the deleted gap is nonempty. This gives a direct check on which extra constraint caused the loss.

## 9. [proved] A matching upper bound for the one-site recursion

For an arbitrary translation-invariant ring state, pure or mixed, write \(B=1,\ldots,n\), \(C=n+1\), \(A=0\) and let \(1\le n\le L-2\). For each \(n\) use the unrotated Petz map
\[
 {\cal R}_n(X)=
   \sqrt{\rho_{BC}}\big(\rho_B^{-1/2}X\rho_B^{-1/2}\otimes1_C\big)
   \sqrt{\rho_{BC}} .
 \tag{19}
\]
Use support inverses, and prepare a fixed state with trace weight on the orthogonal complement to complete the channel. The trace of the displayed part is \(\operatorname{tr}\Pi_B X\) with \(\Pi_B\) the support projector. The map sends \(\rho_B\) to \(\rho_{BC}\) because \(\rho_{BC}\) is supported on \(\Pi_B\otimes1\). No recoverability inequality is used.

For Hermitian \(a\) at \(A\) and \(b\) at site 1, both of norm at most one, extend \(b\) by identity on the rest of the memory. Define
\[
 \Omega_n(X)=\sqrt{\rho_B}X\sqrt{\rho_B},\quad
 Y_n=\operatorname{tr}_A[(a\otimes1)\rho_{AB}],\quad
 D_n=\rho_B^{-1/2}Y_n\rho_B^{-1/2},\qquad
 c_n=\operatorname{tr} b\Omega_n(b),\quad
 \beta_n=\operatorname{tr} D_n\Omega_n(D_n).
\]
Use \(B=1,\ldots,n\) in these definitions also at \(n=L-1\). Since \(-\rho_B\le Y_n\le\rho_B\), \(D_n\) is a Hermitian contraction and \(\Omega_n(D_n)=Y_n\). Both \(c_n\) and \(\beta_n\) lie in \([0,1]\). In a diagonal basis of the state, \(\operatorname{tr}X\Omega_n(X)=\sum_{ij}\sqrt{p_i p_j}|X_{ij}|^2\le\operatorname{tr}\rho_B X^2\) by the arithmetic-geometric mean inequality.

The real symmetric form on Hermitian operators
\[
 Q_n(X,Y)=\operatorname{tr}X\Omega_n(Y)-
       \operatorname{tr}(X\otimes1)\Omega_{n+1}(Y\otimes1)
 \tag{20}
\]
is positive semidefinite. Here is a finite-dimensional proof. Start with an invertible \(\rho_{BC}\), and let \(\Delta_\sigma(X)=\sigma X\sigma^{-1}\) on Hilbert-Schmidt space. This is a positive operator with square root \(X\mapsto\sqrt{\sigma} X\sigma^{-1/2}\), as is seen on matrix units in its eigenbasis. The map
\[
           V:X\sqrt{\rho_B}\mapsto(X\otimes1)\sqrt{\rho_{BC}}
\]
is an isometry by partial trace. Computing matrix elements on \(X\sqrt{\rho_B},Y\sqrt{\rho_B}\) gives \(V^\dagger\Delta_{\rho_{BC}}V=\Delta_{\rho_B}\), since the uncompressed inner product becomes \(\operatorname{tr}(X^\dagger\otimes1)\rho_{BC}(Y\otimes1)\). For any positive \(G\), \((V^\dagger\sqrt G V)^2\le V^\dagger GV\) by \(VV^\dagger\le1\). Taking the operator square root preserves order. To check the latter, diagonalize in the identity
\[
       \sqrt X=\frac1\pi\int_0^\infty X(X+t1)^{-1}\,\frac{dt}{\sqrt t}.
\]
For a positive scalar the substitution \(t=x u^2\) gives the identity, and zero follows directly. The integrand is increasing since \(X(X+t1)^{-1}=1-t(X+t1)^{-1}\), and inversion reverses positive definite order by conjugating the comparison with the smaller matrix's inverse square root. Hence \(V^\dagger\sqrt G V\le\sqrt{V^\dagger G V}\). Evaluating for \(\Delta_{\rho_{BC}}\) on \(X\sqrt{\rho_B}\) gives (20). For a singular state mix it with an arbitrarily small multiple of the normalized identity and take the limit in (20). The square root is continuous in finite dimension, also seen by taking convergent subsequences of the bounded positive square roots and using uniqueness of the positive square root.

In particular \(Q_n(b,b)=c_n-c_{n+1}\ge0\). Completing a second square gives
\[
 \begin{split}
 0&\le \operatorname{tr}(D_{n+1}-D_n\otimes1)
                    \Omega_{n+1}(D_{n+1}-D_n\otimes1)\\
  &=\beta_{n+1}-\beta_n-Q_n(D_n,D_n).
 \end{split}
 \tag{21}
\]
The cross term before collecting is \(-2\operatorname{tr} D_nY_n=-2\beta_n\) by partial trace. The exact original minus recovered expectation of \(a\otimes b\) is \(Q_n(D_n,b)\), by (19). Thus for this observable the error obeys
\[
   |\delta_n(a,b)|\le
      \sqrt{(\beta_{n+1}-\beta_n)(c_n-c_{n+1})},\qquad
      \sum_{n=1}^{L-2} |\delta_n(a,b)|\le1 .
 \tag{22}
\]
The first bound follows from Cauchy-Schwarz for the positive form, the second from Cauchy-Schwarz and telescoping. Equation (22) holds without translation invariance. Iteration as a stationary recursion uses it.

The two-site differences have zero one-site partial traces, since the channel is trace preserving and has the exact output marginal. Thus scalar and gauge terms drop out. Center a representative of \(h\) of norm \(M\), or take a minimizing sequence. Expand it in a product of Hermitian Hilbert-Schmidt orthonormal bases on the two sites. Every basis element has operator norm at most one. The sum of the absolute coefficients is at most \(d^2\|h\|_{\rm HS}\le d^3 M\) for the centered representative, by the number \(d^4\) of coefficients. The same map (19) was used for every basis element. It follows that
\[
  \sum_{n=1}^{L-2}
  \left|\operatorname{tr} h(\rho_{\rm read}^{(n)}-\rho_2)\right|
       \le d^3 M .
 \tag{23}
\]
For \(L\ge3\) there is a memory length with absolute energy error at most \(d^3 M/(L-2)\). For \(L=2\) this range of lengths is empty. The one-site stationary recursion needs \(O(M/L^2)\) per bond for the proposed bound. Equations (9) and (15) to (17) show that even choosing an optimal exact-extension channel and a ground state cannot generally give this extra power. In the examples the optimal unrestricted energy is much better than the recursive trial energy.

## 10. [proved] A uniform bound linear in the inverse number of scales

The same positive form improves one of the two losses of Theorem A in `_C201_PROOF.md`. The construction still has a tower of length scales. I give all details because no external recovery theorem is required for this variant.

Theorem 2. Fix \(d\ge2\), \(N\ge1\), \(0<\delta\le1\). Generate integers
\[
 b_1=1,\quad t_i=b_i+1,\quad q_i=d^{t_i},\quad
 K_i=\lceil q_i^6/\delta^2\rceil,\quad b_{i+1}=(K_i+1)t_i.
\]
For every \(L\ge 2 b_{N+1}\), every translation-invariant state of the ring, and every \(k\ge2\), there is a \(kL\)-ring state with energy at most
\[
 kL\operatorname{tr}(h\rho_2) + k M F,\qquad
        F=\frac{2d^3}{N}+3\delta+2\sqrt{2\delta}.
 \tag{24}
\]
In particular \(E_{2L}-2E_L\le 2MF\), \(Le_0-E_L\le MF\). Taking \(\delta=N^{-2}\) gives \(F\le (2d^3+6)/N\), compared with the \(N^{-1/2}\) recovery term in the supplied theorem. The integer thresholds here are different. This is a rate in the number of scales, with no useful small-length constant and no power law in \(L\).

### 10.1. A scale chosen for the connecting energy

Center the gauge so that \(\|h\|=M\). Such a representative exists by closedness of the finite-dimensional linear space of scalar and telescoping shifts, restricting to a bounded norm ball when taking the infimum. Expand \(h=\sum_\nu h_\nu a_\nu\otimes b_\nu\) as in §9.

For a single site \(A\) and any memory set \(B\) containing its adjacent site in a chosen direction, the definitions of \(c_B,\beta_B\) in §9 still apply. Use the first observable on \(A\), the second on the adjacent site. For any nested memories \(B\subset B'\) excluding \(A\), (19) to (22) hold with \(C=B'\setminus B\), regardless of geometry. Thus \(c\) decreases and \(\beta\) increases. The absolute bond error for that product observable under (19), extending \(B\) to \(B'\) with the original input, is at most
\[
        \tfrac12\big(\beta_{B'}-\beta_B+c_B-c_{B'}\big).
 \tag{25}
\]
If \(B\) contains the first \(b_i\) contiguous neighbors and \(B'\) lies within the first \(b_{i+1}\) neighbors, this is at most the same expression on the two contiguous memories of those lengths.

Compute these contiguous bounds for both orientations. At the left endpoint use \(a_\nu\) at the endpoint and \(b_\nu\) on its first neighbor. At the right use \(b_\nu\) at the endpoint and \(a_\nu\) on its first neighbor to the left. Multiply by \(|h_\nu|\) and sum over \(\nu\) and the two directions. By translation invariance the resulting number depends only on \(i\). Its sum over \(i\) is at most \(2\sum_\nu|h_\nu|\le2d^3M\) by telescoping. Choose an \(i\) where it is at most \(2d^3M/N\).

In particular suppose a segment consists of a left endpoint, a buffer of \(b_i\) sites, a gap, a second buffer of \(b_i\) sites and the right endpoint. The segment has length at most \(b_{i+1}\). Use the union of buffers as \(B\), and \(B'\) the whole interior. The same Petz channel on \(B\) works for both endpoint estimates. The estimate for each endpoint ignores the other endpoint by tracing it out. With the original input marginal, the total absolute error on the two connecting bonds is at most \(2d^3M/N\), and every bond inside \(B'\) is exact.

### 10.2. An elementary decoupling calculation

Write \(t=t_i,\ q=q_i,\ K=K_i\). Let \(U,W_1,\ldots,W_K\) be consecutive \(t\)-site windows. Choose any Hilbert-Schmidt orthonormal Hermitian basis \(G_\alpha\) on a window. The operators
\[
      E_{\alpha,\pm}=\frac{1\pm G_\alpha}{2q^2},
        \qquad X_{\alpha,\pm}=\pm q^2 G_\alpha
\]
define a measurement and its linear inverse, since \(\|G_\alpha\|\le1\), the effects sum to the identity, and \(\sum_y\operatorname{tr}(Z E_y) X_y=Z\) by expansion in the basis. The inverse outputs have trace norm at most \(q^{5/2}\) by Cauchy-Schwarz.

For the estimate measure successive \(W_j\) in this way. Denote by \(r_v\) the conditional state on \(U\) after record \(v\), and by \(p_v\) the weight of the record. Ignore zero weights. Each \(r_v\) is the weighted mean of its children. Expanding the square gives
\[
 \sum_{j=1}^K\sum_{|v|=j-1,y}p_{vy}\|r_{vy}-r_v\|_{\rm HS}^2
      = \sum_{|v|=K}p_v\operatorname{tr} r_v^2
          -\operatorname{tr} r_{\varnothing}^2\le1 .
\]
Choose \(j\) with its term at most \(1/K\). For the actual construction measure only \(W_1,\ldots,W_{j-1}\), leaving \(W_j\) in conditional state \(s_v\). Applying the linear inverse on \(W_j\) in the estimate gives
\[
 \begin{split}
   \rho_{U W_j}-\sum_v p_v r_v\otimes s_v
     &=\sum_{v,y}p_{vy}(r_{vy}-r_v)\otimes X_y,\\
   \left\|\rho_{U W_j}-\sum_v p_v r_v\otimes s_v\right\|_1
     &\le q^{5/2}\sqrt q/\sqrt K\le\delta .
 \end{split}
 \tag{26}
\]
Here the trace norm of a tensor product is the product of its trace norms by its singular values, and the mean of the Hilbert-Schmidt norms is bounded by their root mean square. 

### 10.3. Correcting the buffer marginal and counting bonds

Take the segment from \(U\) to \(W_j\), with \(U\) consisting of the left endpoint and its buffer, and \(W_j\) of the right buffer and endpoint. The removed gap has length \(g=(j-1)t\). Use the conditional state of its complementary arc \(k\) times in a cyclic product with a common record \(v\), then mix with weights \(p_v\). At each join the input on the windows is the product mixture in (26). Denote this input by \(\xi\) and the original two-window state by \(\tau\). The buffer marginal \(r=\xi_B\) can be corrected to \(s=\tau_B\) using the following channel from `_C201_PROOF.md` §2.7, proved here for completeness.

Set \(z=\|r-s\|_1/2\le\delta/2\), \(T=s+(r-s)_+\), \(D=\sqrt s\,T^{-1/2}\) on its support and zero elsewhere. Then \(T\ge r,s\), \(\operatorname{tr}(T-r)=\operatorname{tr}(T-s)=z\), \(D^\dagger D\le1\), and \(DrD^\dagger\le DTD^\dagger=s\). Complete \(X\mapsto DXD^\dagger\) by preparing the normalized residual \(s-DrD^\dagger\) with weight \(\operatorname{tr}(1-D^\dagger D)X\). Use any state if the residual vanishes. This sends \(r\) to \(s\) and its residual branch has weight at most \(z\) on \(r\), by comparison with \(T\). Moreover
\[
  \|(1-D)\sqrt r\|_{\rm HS}^2\le
   \|(1-D)\sqrt T\|_{\rm HS}^2=\|\sqrt T-\sqrt s\|_{\rm HS}^2\le z ,
\]
since \(\sqrt T\ge\sqrt s\) as proved in §9. On any extension of \(r\) the same estimate holds with the identity on the other registers. Splitting \(D\xi D^\dagger-\xi\) at one factor at a time and factoring \(\xi=\sqrt\xi\sqrt\xi\) bounds its trace norm by \(2\sqrt z\), using \(\|XY\|_1\le\|X\|_{\rm HS}\|Y\|_{\rm HS}\) (take the polar decomposition of \(XY\) and apply scalar Cauchy-Schwarz to matrix entries). The full correction changes the extension by at most \(2\sqrt z+z\).

After correction apply (19) from \(B\) to \(B'\) at each join. Its input marginal is now exact and hence the entire output interior is exact. Relative to using the original input \(\tau\), the corrected input differs by at most \(\delta+\sqrt{2\delta}+\delta/2\). Channels contract this trace norm on Hermitian differences by applying positivity and trace preservation separately to the two spectral parts. The two additional energy errors total at most \(M(3\delta+2\sqrt{2\delta})\). Adding §10.1 gives (24) per join in units of \(M\).

The buffers are disjoint since \(2b_i+g\le b_{i+1}-2\le L/2-2\). There are \(L-2b_i-g-1\) untouched bonds per arc, \(2b_i+g-1\) exact interior bonds per join, and the two read bonds. This gives \(L\) bonds per copy. The energy of every untouched bond averaged over the measurement is the original one. This proves (24). Taking a translation average of a ring ground state gives the doubling bound at \(k=2\). For the bulk statement divide by \(k\) and take \(k\to\infty\). To see convergence directly, the open energies plus \(M\) are subadditive by product gluing and bounded below linearly. Dividing a length into blocks of a fixed size and a bounded remainder gives a limsup per site at most the ratio for that fixed size. Infimizing gives convergence, and closing one bond changes the total by at most \(M\).

## 11. [proved] Matching obstruction if one first decouples the full windows

The tower in (24) still costs far too much. The inverse number of tower scales is sharp for the following combination of errors. This section is about a state-independent method of proof. It does not need the selection construction.

In the equal-buffer geometry of `_C201_PROOF.md` §2 write \(u=w=b\), \(m=2b+g\), \(b\ge1\), \(g\ge0\), \(m+2\le L/2\). The windows, including their endpoints, are
\[
               U=[0,b],\qquad V=[b+g+1,m+1].
\]
Suppose the actual input \(\xi_{UV}\) is separable across \(U|V\), and one fixed channel on the two buffers rebuilds the interior \(1,\ldots,m\) with its exact original marginal. The channel may include the marginal correction. Define
\[
 z_{\rm in}=\|\xi_{UV}-\rho_{UV}\|_1,\qquad
 B_{\rm out}=\langle h_{0,1}+h_{m,m+1}\rangle_{\rm out}
                         -2\operatorname{tr}h\rho_2 .
\]
This is the setting in which the common record prepares the two windows, and the channel acts on the buffers without a separate record input. Full-window trace control alone cannot bound the effect of a channel given additional side information.

Theorem 3. Set \(s_1=16,\ s_{i+1}=2^{s_i}\) and \(L=s_{J+1}\), \(J\ge1\). There is a fixed projector bond at \(d=240\) and a translation-invariant mixed zero-energy ring state at each such \(L\) for which, simultaneously for every choice above,
\[
                B_{\rm out}+z_{\rm in}\ \ge\ \frac{1}{16(2J+1)} .
 \tag{27}
\]
Conversely, (24) and (26) give a joint upper bound \(O_d(1/J)\) for the same two quantities in units \(M=1\) on these lengths, for arbitrary ring states at fixed \(d\). This comparison only concerns procedures charging both errors. Large mismatch might itself be harmless for the connecting energy.

### 11.1. A multiscale state

Use an orthogonal direct sum of three alphabets on each site, with a uniform choice of summand around the ring. The bond costs one for mismatched summands. In the first summand it acts by \(P_+\) on \(a_i,b_{i+1}\), and in the other two it vanishes. Thus all bonds commute. Use a mixture of \(2J+1\) states with equal weights \(\mu=1/(2J+1)\), translation averaging each. They are as follows.

* The first alphabet has three qutrits and two binary flags, dimension \(108\). Use \(J\) dense states (5), one at each forward distance \(r=2s_i\) for \(1\le i\le J\). The flag word of §3 with \(q=r\) has period \(s_i\). All distances are less than \(L-1\) and all periods divide \(L\).
* The second alphabet has a qubit and a delimiter bit, dimension \(4\). For each \(1\le i\le J\) partition the ring into consecutive blocks of size \(s_i\), marking their first sites. Group them in regions of length \(F_i=\min(L,s_i 2^{s_i})\). These lengths divide \(L\) since all are powers of two and \(s_i 2^{s_i}\le L\) when \(i<J\). Regard a block as a system of dimension \(2^{s_i}\) using its qubits. Within each region put the completely alternating vector on the \(F_i/s_i\) blocks, using that many orthonormal basis elements of the block. Namely sum over their permutations with permutation signs and divide by the square root of the factorial. This is possible because \(F_i/s_i\le2^{s_i}\). Different regions are independent. These are \(J\) terms in the mixture.
* The third alphabet has dimension \(128\). Use a product of fully alternating vectors on consecutive regions of 128 individual sites, one term in the mixture.

The dimension is \(108+4+128=240\). The construction of one large alternating block is the obstruction described in `_C201_PROOF.md` §2.9. Here the blocks at different scales are used together with the smaller three-qutrit test. The original ring state has zero energy term by term. \(M=1/2\) by the same repeated product-vector test as in §6.4, using the second summand for zero and identical \(a,b\) in the first for one.

### 11.2. The two alternatives

If \(m+2\le96=6s_1\), the third summand supplies the following test. Select the third alphabet at the two sites \(b,b+g+1\), project locally onto it and take their swap, zero on failed selections. The resulting operator has norm at most one and nonnegative expectation on any separable input, since on product factors the swap expectation is the trace of a product of positive matrices. In different regions the two sites are independent and maximally mixed, giving swap expectation \(1/128\), while in the same region it is \(-1\). The fraction of translations in the same region is \(1-(g+1)/128\ge1/4\). Thus the original swap expectation is at most \(-\mu(1/4-1/128)\), and \(z_{\rm in}\ge\mu/8\).

For \(b\ge 2s_1\), let \(i\le J\) be largest with \(2s_i\le b\). If \(i=J\), or if \(m+2\le6s_{i+1}\), use the second alphabet at scale \(i\). In each window select the delimiter strings of period \(s_i\) with their allowed phases. A window with at least \(2s_i\) sites identifies this period by the first two consecutive delimiters, excluding all other scales. Within each selected string choose the first whole block in the window. Test the swap of those two blocks' qubits, conditioned on the local selections, zero on failure. This operator again has norm at most one and nonnegative expectation on separable states. Indeed measuring the local strings and extracting the blocks are local operations. At scale \(J\) the two blocks are always in one region. Otherwise the fraction of translations for which a region boundary separates them is at most \((m+2)/F_i\le6/s_i\le3/8\), by counting boundaries in the enclosing segment. The same-region swap is \(-1\), and any other expectation is at most one. Hence \(z_{\rm in}\ge\mu/4\).

In all remaining cases there is a dense distance \(r\) in the discarded gap
\[
                         b<r\le b+g .
\]
Indeed for \(b<2s_1\) and \(m+2>6s_1\) take \(2s_1\). Otherwise \(i<J,\ b<2s_{i+1}\) and \(m+2>6s_{i+1}\), so take \(2s_{i+1}\), using \(b+g=m-b\).

Apply the same channel to the original, possibly entangled, \(\rho_{UV}\) for comparison. On the actual rebuilt interval let \(G\) test the first alphabet and its flags recognizing any dense distance \(r'\le m\), and project onto the alternating subspace of \(b_1,c_{r'}\) there. On the actual output this test has total weight \(\sum_{r'\le m}d_{r'}\), with \(d_{r'}\) the mixture weight of that distance. There is no weight in a recognized block outside its alternating support. On the comparison output the test has weight at least this much minus \(z_{\rm in}/2\), and the total bad mass in recognized blocks is at most \(z_{\rm in}/2\), by contractivity.

For the comparison, only dense input weight with \(r'\) actually in a buffer can escape the charge of §2. Indeed a third leg elsewhere, including at the other untouched endpoint, is traced out in computing the left bond. It leaves the mixture of Schmidt ranks at most two. The other alphabets cost one on any first-alphabet output. Thus at least \(\mu-z_{\rm in}/2\) of the projected weight is charged, since the chosen gap distance is missing. By (18) applied inside the recognized blocks, the comparison left bond costs at least
\[
           \tfrac18(\mu-z_{\rm in}/2)-z_{\rm in}/2 .
\]
The actual left bond loses at most another \(z_{\rm in}/2\), being an effect. In particular \(B_{\rm out}+(17/16)z_{\rm in}\ge\mu/8\). Positivity of both costs gives (27).

Finally take \(N=\lfloor J/2\rfloor\), \(\delta=N^{-2}\) in Theorem 2 for large \(J\). Its recurrence has \(\log_2 b_{i+1}\le C_d(b_i+1)+C\log_2(N+1)\) for fixed constants. By induction \(b_i\le\sqrt{s_{J-N+i}}\) for \(1\le i\le N+1\). At each step the log bound is at most \(s_{J-N+i}/2\) for all sufficiently large \(J\), since the smallest such \(s\) already exceeds \(2^{J/2}\). Hence \(2b_{N+1}\le L\). The resulting \(z_{\rm in}\le\delta\) and the two connecting errors bounded in §10 give the claimed upper order. The examples in Theorem 3 have \(E_{2L}=2E_L=0\).

## 12. [proved] Sharp loss for ordinary Petz already on pure qubit rings

For the specified channel (19) there is a smaller obstruction with a pure input. The quantifiers on the channel and on ground-state selection are weaker than in Theorem 1.

Theorem 4. For \(h=|11\rangle\langle11|\) and infinitely many \(L\), there is a translation- and reflection-invariant pure qubit ground state for which every ordinary one-site Petz recursion from §9, \(1\le n\le L-1\), costs at least \(1/(7560L)\) per read bond, in either direction. This includes \(n=L-1\) with the entire original ring as the output reference. Other ground states of this Hamiltonian can have zero cost. The theorem is a test of the particular channel with an arbitrary ground state as input.

### 12.1. A complementary-memory identity for pure states

Partition a pure state into \(X,z,Y\), where \(X\) and \(Y\) are the two memories on either side of the read bond and \(z\) is the site to be appended at the far end. In the forward direction \(X=1,\ldots,n\), \(z=n+1\), \(Y=n+2,\ldots,L\) with site \(L\) identified with site zero. Take observables \(a\) on \(Y\) and \(b\) on \(X\). The read expectation of \(a\otimes b\), obtained by (19) from \(X\) to \(Xz\), equals the expectation obtained by (19) from \(Y\) to \(zY\). Here each memory has at least one site. This holds without translation invariance.

In product bases let \(P_j\) be the matrix of wavefunction coefficients with \(z=j\), row on \(X\) and column on \(Y\). Write
\[
 R^2=\sum_jP_jP_j^\dagger=\rho_X,\quad
 S^2=\sum_jP_j^\dagger P_j=\rho_Y^{\mathsf T},
\quad
 D_X=R^{-1}\sum_j(P_j a^{\mathsf T}P_j^\dagger)R^{-1},\qquad
 D_Y^{\mathsf T}=S^{-1}\sum_j(P_j^\dagger b P_j)S^{-1}.
\]
Use positive roots and support inverses. The \(jk\) block of \(\sqrt{\rho_{Xz}}\) is \(P_j S^{-1}P_k^\dagger\). Indeed this block matrix is positive and squaring it gives \(P_jP_k^\dagger\), since every \(P_j\) kills the kernel of \(S\). The corresponding block of \(\sqrt{\rho_{zY}^{\mathsf T}}\) is \(P_j^\dagger R^{-1} P_k\). Thus the forward answer is
\[
 \begin{split}
 \operatorname{tr}\big[(D_X\otimes1)\sqrt{\rho_{Xz}}(b\otimes1)
                                  \sqrt{\rho_{Xz}}\big]
       &=\sum_j\operatorname{tr}D_X P_j D_Y^{\mathsf T}P_j^\dagger .
 \end{split}
 \tag{28}
\]
Transposing the reverse expression and using the other block formula gives the same sum, by cyclicity. In particular for the same ordered physical bond one can compute the cost using the shorter of the two memories. When \(n=L-1\) the reference is pure, so (19) prepares this pure state independently of the external site. To see this, compress the middle argument in (19) between the two rank-one projectors. The scalar is the trace of the input on the support.

### 12.2. A pure state with separated triples

Take \(L=2^\nu\) for \(\nu\) itself a power of two, \(\nu\ge128\), and \(B=64\nu\). Then \(16B\) divides \(L\). For a chosen distance \(2\le r\le L/2\), a start \(i\) puts
\[
             |\chi\rangle=(|100\rangle-2|010\rangle+|001\rangle)/\sqrt6
 \tag{29}
\]
on \(i,i+1,i+r\), respectively. There is just one excitation per triple. Different triples will have all their sites at cyclic distance at least four from one another. The remaining qubits outside specified binary headers are zero.

Here is the list of components, first in the forward orientation. Include every translate and use equal amplitudes over translates.

* Give total squared amplitude \(1/2\) within this orientation equally to the short distances \(r=2,\ldots,2B\). Put one start at offset \(6B\) in every cell of length \(16B\).
* Give the remaining half equally to long distances \(r=2B+1,\ldots,L/2\). Use cells of length \(B\). The placement of starts is specified below.

In both cases cells are numbered from zero. At offsets \(0,2,4,7\) for long distances, or \(0,3,6,8\) for short distances, set four header bits to one. At \(12+4j,\ 0\le j<2\nu\), put the successive bits of \(r-1\) and of the cell number in two fields of \(\nu\) bits. Reserve positions \(0,\ldots,8\nu+8\) in each cell for this information, leaving unassigned bits zero. Forbid triple sites also within three of that reserved interval.

For long distances this excludes at most \(8\nu+15\le B/4\) sites per cell. At least \(L/4\) starts remain possible before checking conflicts, since each start has three offsets. Visit possible starts in increasing order, taking each unless some site in it is within three of a site already taken. A selected start excludes at most \(3\cdot7\cdot3=63\) candidates including itself, by choosing the two offsets and their displacement. Thus at least \(L/252\) starts are selected. In the short case the stated starts and their third sites lie between offsets \(6B\) and \(8B\), farther than \(2B\) from every header and every other triple.

Take the equal positive superposition of the forward vector and its spatial reflection, with normalization \(1/\sqrt2\). To check normalization and orthogonality, consider a basis word of any component. The only ones at separations two or three come in the header gap patterns \(2,2,3\) or \(3,3,2\), or their reversals \(3,2,2\) and \(2,3,3\). These four patterns are distinct. The other header ones have gaps at least four from each other and from the identifying pattern. Different triples are separated and each triple contains only one occupied site. Thus a substring containing one whole cell recognizes its type and direction by the three successive gaps, locates the bit field and reads the distance and cell number. For identification one can select a complete aligned cell in the substring. In particular any interval of length \(32B\) resolves all components, and one of length \(2B\) distinguishes every long component from all others, including the short ones. The cell number resolves translation by whole cells. Distinct components have disjoint computational supports on the resolving intervals. Consequently the prescribed weights normalize the pure superposition. It is invariant under translations and reflection. Every basis word is allowed by the hard-core constraint. Hence \(E_L=0\), and \(M=1/2\) by the constant zero and constant one product-vector tests.

### 12.3. Memories in the range \(2B\le n\le L/2-1\)

Use \(P=|1\rangle\langle1|\) and
\[
    D_n=\rho_{1\ldots n}^{-1/2}
          \operatorname{tr}_0(P_0\rho_{0\ldots n})\rho_{1\ldots n}^{-1/2}.
\]
The read energy is
\[
      \operatorname{tr} P_1\sqrt{\rho_{1\ldots n+1}}\,
                    (D_n\otimes1)\sqrt{\rho_{1\ldots n+1}} .
 \tag{30}
\]
For all \(n\le L/2-1\) both marginals in this formula are mixtures over the component list. The traced complement contains at least \(32B\) consecutive sites, killing all cross terms by §12.2. For \(n\ge2B\) each long component is an orthogonal block already on sites \(1,\ldots,n\). Thus the weights cancel within \(D_n\) on those blocks. The output reference marginal splits by the same blocks on its first \(n\) sites. The read projectors are diagonal in the word basis, so (30) is a sum of nonnegative costs weighted by the block masses.

Consider \(r=n+1\) and the forward translates with a start at zero. Their combined weight is at least \(1/(2\cdot252 L)\) by the orientation and long-distance weights, the at most \(L/2\) choices of distance and the packing bound. Only the selected triple matters in each of these terms. The joint factor for the other groups in \(D_n\) is the support projector of their memory state, which acts as identity on the support of their extended marginal. On the first memory bit \(D_n=(1/2)|0\rangle\langle0|\), since the bit has diagonal entry \(2/6\) at zero and the trigger contributes \(1/6\) to it. The reference on that bit and the added bit is a mixture with weights \(1/6,5/6\) of \(|00\rangle\) and \((-2|10\rangle+|01\rangle)/\sqrt5\). Its square root has entry \(-2/\sqrt{30}\) from \(01\) to \(10\). This gives cost \(1/15\). Multiplying by the selected weight gives \(1/(7560L)\).

### 12.4. Short memories, without identifying any component

Let \(1\le n<2B\). For each short distance, the forward starts at a specified site have total weight
\[
                     w=\frac1{4(2B-1)16B}\ge\frac1{128B^2}.
\]
In the reduced mixture every component conserves excitation number as a density matrix. In particular the memory vacuum is a one-dimensional block. Taking \(r=n+1\) and start zero gives numerator at least \(w/6\) on this block of \(D_n\), with denominator at most one. Hence \(D_n\ge(w/6)|0^n\rangle\langle0^n|\).

On the one-excitation block of \(\rho_{1\ldots n+1}\), write \(T\) for the matrix in the basis \(e_i\) indicating the occupied site. We claim that every off-diagonal is real and nonpositive, with \(T_{1,n+1}\le-w/6\). The moving excitation must be in the same triple in the two basis words of a matrix element, since each group's marginal conserves number. Long components can contribute only the negative entry between the first two legs, as their other separations are at least \(2B\) in both directions around the ring. For short components any window of the stated size meeting a triple contains no other triple or header. For two positions at separation \(j\), \(1\le j\le2B-1\), the forward short term from the second and third legs at \(r=j+1\) contributes \(-2w/6\). The only possible positive term comes from the first and third legs at \(r=j\), contributing \(w/6\) when \(j\ge2\). At \(j=1\) the first and second legs contribute additional negative terms. The reflected short terms obey the same sign bound, since reflection preserves separation. This proves the claim.

For a positive contraction \(T\) with nonpositive off-diagonals, \(1-T\) is entrywise nonnegative, and
\[
      \sqrt T=1-\sum_{j\ge1} a_j(1-T)^j,\qquad
      a_1=1/2,\quad a_{j+1}=a_j\frac{j-1/2}{j+1}>0.
\]
The scalar series follows by substituting into \(2(1-x)f'(x)=-f(x)\) at \(f(0)=1\). It holds first for \(x<1\) in \([0,1]\), and the coefficients sum to one by taking \(x\uparrow1\) in the positive sum. Hence it holds also on the spectrum including \(x=1\). Entrywise, \((\sqrt T)_{1,n+1}\le T_{1,n+1}/2\). Using just this term in (30) gives
\[
       \langle h\rangle_{\rm read}\ge (w/6)(w/12)^2
                          \ge \frac{1}{2^{31}B^6}.
\]
Here \(2^{31}B^6\le L\), since \(31+6(6+\log_2\nu)\le\nu\) at \(\nu=128\) and at each successive doubling.

By reflection and (28) this covers the remaining lengths through \(L-2\). At \(n=L-1\) the cost is the square of the one-site occupation. The four fixed ones per cell of at most \(16B\) sites alone give occupation at least \(1/(4B)\), which suffices. This completes the proof. All flags and placements here use only the two physical levels. The diagonal Hamiltonian itself allows unrestricted doubling at zero cost. In particular this channel obstruction gives no indication of an unbounded physical defect.

## 13. [proved] What remains after optimizing a one-ended channel

There is also a complementary-memory formula for the optimum. This time there is no square root of a state in the objective. Let the input ring be pure, \(X=1,\ldots,n\), \(Z=n+1,\ldots,n+s\), \(Y=n+s+1,\ldots,L\), and initially suppose \(Y\) is nonempty. Let \(U=ZY\), \(V=X'Z'\), with \(X'Z'\) a separate copy of \(XZ\). The read sites are the last site of \(U\) and first of \(V\). Then
\[
 \min_{\mathcal R:\mathcal R(\rho_X)=\rho_{XZ}}
     \langle h\rangle_{\rm read}
    = \min_{\sigma_{UV}:\,\sigma_U=\rho_{ZY},\,\sigma_V=\rho_{XZ}}
             \operatorname{tr}(h_{\rm read}\sigma_{UV}).
 \tag{31}
\]
In particular the optimum is equal for growth from the reverse direction with initial memory of length \(L-n-s\) and the same increment \(s\). All the optimizing trial states on the right have \(L+s\) sites, but only one bond energy is optimized. There is no assertion that the other seam is cheap.

To prove (31), a channel on \(X\) applied to the pure ring gives a feasible coupling. Conversely diagonalize \(\rho_U\) on its support with eigenpairs \((p_i,|i\rangle)\). In a Schmidt basis the pure ring is \(\sum_i\sqrt{p_i}|i\rangle_U|i\rangle_X\). A purification of a feasible coupling has the form \(\sum_i\sqrt{p_i}|i\rangle_U|v_i\rangle_{V E}\), with orthonormal \(v_i\) by the marginal on \(U\). Send \(|i\rangle_X\) to \(|v_i\rangle\) isometrically and trace out \(E\), completing off the support by a preparation. This realizes the coupling. For growth in reverse, \(Y\) purifies \(XZ\), so the very same feasible set results with the roles exchanged. If \(n+s=L\), the reference on \(V\) is pure, forcing a product across \(U,V\) as in §12.1.

Here is a check specific to the qubit projector. Compress the endpoint number projectors to the supports of the two fixed interval marginals on the right of (31), obtaining positive contractions \(T_U,T_V\). Let \(Q_i\) project onto the kernel of the compression within the support, \(q_i=\operatorname{tr}\rho_i Q_i\), and let \(\alpha_i\) be its least strictly positive eigenvalue, zero if none. Positivity of the summands of a marginal, or direct projection onto its kernel, shows every coupling lives on the product of supports. Thus
\[
 \operatorname{tr} (h_{\rm read}\sigma)
 =\operatorname{tr}\sigma(T_U\otimes T_V)
 \ \ge\ \alpha_U\alpha_V\max(0,1-q_U-q_V).
 \tag{32}
\]
Indeed \(T_i\ge\alpha_i(1-Q_i)\) and the two projections on distinct factors commute. This is only a lower bound. A sufficient condition for zero cost is the existence of positive parts \(0\le S_i\le\rho_i\), supported on \(Q_i\), with \(\operatorname{tr} S_U+\operatorname{tr} S_V\ge1\). Reduce their weights to \(p,1-p\) by rescaling if necessary. Then
\[
          S_U\otimes(\rho_V-S_V)/p+
               (\rho_U-S_U)\otimes S_V/(1-p)
\]
is a coupling of zero cost, omitting zero-weight terms. For a state diagonal in the bit basis from a translation-invariant hard-core state these parts are available, since a site has zero-bit weight at least \(1/2\) and one can restrict each marginal to bit zero. Noncommuting supports need a separate check.

In fact the optimized cost of Theorem 4's pure state is zero at \(n=L/2-1,\ s=1\). This checks that the two obstructions have different scopes. Both \(U\) and \(V\) now have complements long enough to resolve all the labels of §12, so their marginals are mixtures of the stated placements. In each placement call a qubit potentially occupied if it belongs to a triple or is a fixed one in a header. At most half the sites are potentially occupied. To count them, split the potential sites into consecutive runs around the ring. Each header one is isolated and has at least one unused site after it. A run of triple sites has length at most three, and has at least three unused sites after it unless the next run is in the same triple at a separation of two or three. The latter can occur only in the short cells. For these cells one can count a whole triple together, using three subsequent unused sites after its last position, since there are more than \(2B\) sites to the next header. These assignments do not overlap. Thus for each read endpoint at least half the placement weight in its interval marginal has that bit identically zero, by equal translation weights. Use that part for \(S_i\) in the preceding construction. Formula (31) now supplies the channel.

For the large-dimension obstruction §4, a specified alternating support at the output could receive only a limited total weight of uncharged inputs, regardless of their placements. Here unused blank sites permit reassignment of the two marginals. I have no estimate for (31) for all qubit bonds. Nor is such a channel required for an unrestricted energy comparison.
## 14. [proved] What is left of the doubling question

No compatibility convention is needed for any finite-size claim here. If a constant \(C(d)\) for doubling holds, the bulk comparison follows by summing
\[
 \frac{E_{2^{j+1}L}}{2^{j+1}}-\frac{E_{2^j L}}{2^j}
       \le \frac{C(d)M}{2L\,4^j}.
\]
The left side telescopes to \(Le_0-E_L\), using §10.3, so \(Le_0-E_L\le 2C(d)M/(3L)\). Theorem 2 instead has an error per join of order \(M/N\) at its stated threshold. In particular the factor \(L\) in the question remains uncontrolled. All estimates scale linearly in the energy unit. A scalar shift adds the same amount per bond and the telescoping gauge vanishes on a ring.

For an infrared inference alone, suppose both lengths in an unbounded sequence of pairs \(L,2L\) have the expansion in the question with a common \(e_0,A\) and errors \(o(1/L)\). This is the vacuum-compatibility condition needed for that inference. Subtracting the two expansions gives \(\pi A/4\) in the scaled energy difference. Neither the finite-length obstructions nor the upper bound use this assumption. They give no bound on \(A/M\).

These are the stopping points of the arguments.

1. For growth at one end, the two bounded monotone quantities in (22) pay one reciprocal length. Even choosing the best exact-extension channel cannot in general recover the second power. This conclusion uses the large-alphabet construction. For qubits (31) remains open as a route, and (28) to (30) rule out the ordinary Petz prescription for arbitrary pure ground states.
2. For long arcs, insisting on an original interval marginal can force an energy cost on the two nearby bonds from a correlation with a distant third leg. Giving the two arcs quantum correlations does not remove (12) under the hypotheses of procedure 2. A proof using only local energies might change that correlation. Equations (10) and (12) would then lose their required output weights. Charging the full input trace discrepancy as well has the separate limitation (27).
3. For a disproof, the selection terms in (15) enforce an expensive channel test on the short ring, yet the whole selection energy can be shed on the long ring at cost \(O(L^{-3})\) by (17). The bare triples can also be placed afresh, or the untested third legs discarded. There is no lower bound on arbitrary long-ring states from a bound on these procedures. Even increasing the overall selector strength leaves the upper bound at the end of §6.4, because of the empty sector and the small reward. I did not construct a fast tower or establish a velocity-resolved count outside the supplied classes.
4. In a join unconstrained by full-interval marginals, the remaining estimate is to control the sum of the changes of the interior energies and the two connecting energies by \(O(M/L)\) per copy. Losing \(O(M/L)\) on each interior bond separately would again cost order \(M\) over a macroscopic interval. The selection examples show why discarding remote information can help. They give no general rule for which information to discard for an arbitrary interacting bond.

### Inputs and elementary facts

The starting procedures come from the supplied `_REPORT_bound_rounds.md` §§9.90, 9.92 and `_C201_PROOF.md` §§2.1 to 2.10. The derivation of the upper bound uses the latter's arc geometry and marginal correction. It has no dependency on a recovery theorem or an infrared theory. All special channel, selection, and operator inequalities used above are derived here.

For clarity, the underlying linear algebra can be taken in the following elementary form. A Hermitian matrix on a finite-dimensional complex space has real eigenvalues and an orthonormal eigenbasis. Its smallest eigenvalue is the minimum expectation on unit vectors. Maximize the real expectation on the unit sphere, vary the maximizing vector in each perpendicular direction and its imaginary multiple to obtain an eigenvector, and induct on the invariant orthogonal complement. Diagonalizing \(X^\dagger X\) and normalizing the images of its positive-eigenvalue vectors gives the singular value decomposition of every finite rectangular complex matrix. This also proves the Schmidt statements by treating a bipartite vector as a matrix. Positivity of \(\|u-tv\|^2\) minimized over complex \(t\) gives Cauchy-Schwarz. Compactness arguments are in finite-dimensional real coordinates, where from any bounded sequence one may extract a convergent subsequence successively in each coordinate by bisecting bounded intervals. Closed constraints retain the limit. These arguments suffice also for the norm comparisons and extrema above.


## 15. [numerical] Small checks

Run `python3 -B check_cd63a.py`. The script constructs the alternating tensor from the signs of permutations and tests (1) and (2) as matrix identities. It evaluates (3) on purifications of both helper types. It checks the pin terms at four and six sites and a small example of (13) with a merge and an unrelated cycle. It enumerates the geometry cases in §§4 and 5 at \(R=16\) and checks the placements on the short right buffer.

For the energy checks the script constructs the sparse ring matrix by replacing, in the computational basis, the two digits of each oriented bond. It diagonalizes the swap, a fixed-seed complex Hermitian bond at each dimension, and the qubit XX hopping bond. It includes both orientations at length two. The even XX calibration is \(-2/\sin(\pi/L)\). This is the elementary scalar case in `_C201_PROOF.md` §3.4, with unit hopping, no field and no interaction. To see it directly, alternating site signs change positive to negative hopping at even length. In the sector with \(m\) occupied sites, antisymmetrizing ordered positions gives one-body hopping \(-1\) with seam phase \((-1)^{m-1}\), since crossing the seam moves a particle past \(m-1\) others. Distinct one-body Fourier modes diagonalize the antisymmetrized space by determinants. The \(m\) lowest levels have momenta \((2j-m-1)\pi/L\), \(1\le j\le m\). Summing \(-2\cos k\) by the geometric series gives \(-2\sin(\pi m/L)/\sin(\pi/L)\), minimized at half filling. The empty and full states have zero energy.

For both translation averages and their full-rank regularizations the script checks the Petz marginal, the square completion, the signed product-observable identity and (22), including a disconnected memory. It separately constructs both channels in (28) on pure states and compares the two read density matrices. It checks the selected qubit triple and the root inequality on a small ring carrying the short-distance terms without headers.

The run passed. There were 21 diagonalization pairs, 94 Petz tests and 349504 admissible two-buffer geometries at the test length. The maximum Petz identity residual was below \(10^{-12}\), and the complementary-memory residual was below \(10^{-13}\). The selected qubit cost was \(0.066666666667\) after rounding. A displacement sign in the first version of the right-buffer placement test gave an assertion failure. For cells with offsets \((i-\text{start})\bmod 4R\), the first cell is a lone second leg when \((-\text{start})\bmod4R=1\). The test was corrected and rerun. The large selected model and tower examples are analytic constructions only.
