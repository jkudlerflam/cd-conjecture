# Local obstructions for sparse qubit encodings

See also [the seven- and eight-state families](WALL.md), which attain the same range.

## The six-state trimer needs exactly eight consecutive qubits

**[Proved, computer-assisted]** Fix any nearest-neighbour parent
on the six symbols $0,1,A,B,X,W$ with the following two properties.

* Its off-diagonal support consists of the exchanges of each of
  $A,B,X$ with each bit, the changes
  $A0\leftrightarrow B1$, $A1\leftrightarrow B0$,
  $WW\leftrightarrow XA$, $WX\leftrightarrow WA$,
  $AW\leftrightarrow WB$, $WX\leftrightarrow BW$, and optionally
  $01\leftrightarrow10$. All listed entries except the optional
  pair are nonzero. Their magnitudes and phases are arbitrary.
* For $a,b$ in **different** classes of
  $\{0,1\},\{A\},\{B,X\},\{W\}$, the diagonal entries
  $h_{aa,aa}$ and $h_{bb,bb}$ are distinct.

In particular this covers the [six-state trimer](../d6_trimer_20261218/bond.py)
with all its positive controls fixed, arbitrary fixed $u,\nu$, and
sufficiently small $t>0$. The four constant energies are $0$, $U+a$,
$U+a+2R$, $\mu+J\sim t^7$, respectively.

Take distinct computational basis words of the same length $\ell$,
encode each parent letter by its word, and call the tensor product
map $J_N$. Suppose that for even **one** ring of $N\ge 8$ parent
letters the one-qubit translates of an operator $Q$ on $r$ consecutive
qubits sum to $H$ satisfying
$$
 HJ_N=J_N\left(\alpha\sum_i h_{i,i+1}+\beta I\right),\qquad \alpha>0.
$$
Then $r\ge 8$. This holds without assuming a gap or even Hermiticity of
$Q$. The [range-eight compiler](../qubit_eight_20261218/README.md)
attains the bound with a uniform gap for Hermitian parents on sufficiently
long rings. The statement is specific to exact full-space word encodings.
It leaves open restricted sectors, approximate simulation, other isometries
and direct microscopic qubit constructions. The earlier
[generic bound](../qubit_range_shrink_20261211/lowerbound/README.md)
requires a positive-measure family of parent bonds.

## Proof

Pad a putative shorter interaction to seven sites. Capacity gives
$\ell\ge3$. A bit-head exchange flips two bits separated by $\ell$
at corresponding positions in consecutive words, so $\ell\le6$.
Every required off-diagonal move has to fit inside seven consecutive
bits, from the first changed site to the last inclusive. All the
moves change both parent letters except $WX\leftrightarrow WA$.
In this last case the left neighbour $W$ is specified and no term
on the right bond can contribute, so the indicated amplitude is
again nonzero for every background. On a ring of the stated size
there is no shorter wrapping arc through the complement of the pair.

Repeated copies of cyclic rotations of one word give translates of
one bit string. Translation symmetry equates their diagonal energies.
Thus different energy classes cannot contain rotations of one another.
Global bit complementation lets the first bit of the word for 0 be zero.
The function **books** in [six.py](six.py) tries each injection, pruning
only these rotation, span and complement conditions.

For each surviving assignment, start with a required move. Let $s$
be the span of its flipped bits, $m=7-s$, and keep the input text
from $m$ bits before the first flip through $m$ after the last.
Together with the relative flip positions this determines the
matrix element exactly. Indeed each translated term must contain
all flips, and every such window lies inside the text. This remains
true for an output outside the code space, whose matrix element
must vanish by invariance.

The function **obstruction** tries legal backgrounds around the
required move, using one arbitrary neighbour on each side and
fixed outer words. It looks for another occurrence of the same text
with the first flip at any word offset $j$. For each word overlapping
the text, list all labels matching its visible substring. These choices
are independent. At most six words meet the text, so each choice can
be completed on the given ring. The same flips now have zero amplitude
if any of the following holds.

* The first and last flips are in nonadjacent words.
* Two adjacent words change and their rewrite is absent, including
  output words outside the alphabet.
* A single word changes and its left neighbour does not allow that
  rewrite. When the neighbour is invisible one can choose 0.

No right-neighbour bond ever changes just its left letter. Each
rejection therefore witnesses a literal zero versus nonzero conflict,
without a comparison of small coefficients or a rank tolerance.

| Data exchange | Length | After rotation and span | Nonadjacent | Pair | Single | Left |
|---|---:|---:|---:|---:|---:|---:|
| present | 3 | 72 | 72 | 0 | 0 | 0 |
| present | 4 | 3532 | 1989 | 1535 | 8 | 0 |
| absent | 3 | 72 | 72 | 0 | 0 | 0 |
| absent | 4 | 4344 | 2104 | 2232 | 8 | 0 |
| either | 5 or 6 | 0 | 0 | 0 | 0 | 0 |

## Reproduction and review

Run `python3 six.py` here with the standard library. The complete
search takes about one second on Apple silicon. The script asserts the
candidate counts and empty survivor sets. An earlier C++ search with
extra pruning gave the same exclusion for the nonzero-exchange case.
Codex GPT-6 wrote and ran both, 2026-12-19. No independent review.
