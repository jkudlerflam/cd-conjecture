# Enforcing the five-state alignment with six-site terms

**[Proved.]** On the [five-state alphabet](README.md#qubit-specification)
one can enforce the whole word space and all its translates
using six consecutive qubits per term. A diagonal count of illegal
six-bit windows alone permits phase switches. The construction below
removes them using two reversible matrix-unit pairs. This solves the
alignment part of shortening the seven-site interaction. It does
not by itself implement the parent bond or give a central charge.

## The bond

Use a cyclic one-site invariant sum on $L=5N$ qubits with
$N$ sufficiently large. Write $N_s$ for a cyclic count of $s$.
Let $P$ count six-bit factors absent from all concatenations
of the five words. Put
$$
       v=10010,\qquad w=01111,\qquad Q=N_w,\qquad
       D=N_{0v0}+N_{1v1}.
$$
For bits $a,f$ identified with their integer values, let $V$
sum the replacements $avf\mapsto awf$ with amplitude $a-f$.
This directed sum is exactly the sum of $1v\mapsto 1w$ and
$v1\mapsto w1$ with coefficients $1,-1$. Take
$$
          H=T^4 Q+T^2(V+V^\dagger)+T P+N_v,\qquad T\to\infty.
$$
There is one scale control. With shorter counts padded on the
right, there are at most $25+2+2=29$ diagonal entries in
addition to the two reversible pairs. The hierarchy is physical.
For instance, an isolated four-one run costs $T^4+O(T)$
relative to zeros while a single allowed replacement has
magnitude $T^2$.

## Identification of the limit

By [enumeration](lock.py) the six-bit phases are disjoint
of sizes $10,9,10,5,5$. Joining two individually legal
overlapping six-bit windows gives 57 strings, of which the only
two absent from the seven-bit language are exactly $0v0,1v1$.
Thus $P=D=0$ forces consistent phases and every aligned word
belongs to the alphabet. The encoded space has dimension
$5\cdot5^N$ and lies in $Q=0$.

Starting in $Q=0$, a directed emission creates exactly one
$w$, at its replacement site. One can check all starts within
four sites using [the 225 clean surroundings](lock.py).
The reverse kills $Q=0$. The new $w$ determines the unique
inverse and no other directed move from $Q=0$ can yield
that output. Consequently the second-order return subtracts
the sum over occurrences of $v$ of $(a-f)^2$. The residual
$N_v$ term leaves precisely $D$. At fixed $L$, eliminating
$Q>0$ by a Schur complement therefore gives $T P+D+o(1)$
on $Q=0$ at bounded energies. All other sectors cost
at least one asymptotically. In particular a bounded added
interaction has its $Q=0$ compression added to this effective
operator. To exclude phase defects too, one may multiply
the displayed Hamiltonian by a further large constant before
adding that interaction, taking $T\to\infty$ first.

## Uniform rotation

For $T$ large there is a bounded-depth local circuit $W$
such that in quadratic form
$$
 \left| W H W^\dagger-(T^4Q+T P+D)\right|
                   \le C T^2 Q+C L/T .
$$
Here the two-sided bound compares signed forms. Use the
[local rotation argument](LOCAL.md#local-operator-bounds)
with generator $S/T^2$, where $S$ is the directed sum
restricted to inputs with no $w$ within 12 starts of the
replacement, minus its adjoint. On these inputs the change
in $Q$ is exactly one. Hence $R=V+V^\dagger+[S,Q]$
is bounded in form by $C Q$ since both endpoints of each
omitted entry contain a nearby $w$. The palindromic circuit
changes $T P+N_v$ by $O(L/T)$ and the other terms give
$$
      T^4 Q+T^2 R+\tfrac12[S,V+V^\dagger]+\tfrac12[S,R]
                    +O(L/T^2).
$$
Between configurations locally free of $w$, the last two
commutators with their factors give exactly $D-N_v$.
Indeed only overlapping local summands contribute, $R$
kills clean inputs and outputs, and returning to a clean
neighbourhood forces the unique inverse. Use a fixed
enlargement covering both supports and all affected tests.
After subtracting $D-N_v$, each remaining local entry
has an endpoint with a nearby $w$. Summing the entrywise
bound $2|xy|\le T^2|x|^2+T^{-2}|y|^2$ with $x$ the
defective endpoint gives $O(T^2 Q+L/T^2)$ as required.

Codex GPT-6, 2026-12-20. No independent review.
Run `python3 lock.py` here with standard Python 3.
The exact finite checks complete in less than a second.
