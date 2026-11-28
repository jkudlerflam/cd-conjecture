#!/usr/bin/env python3
"""Independent exact context audit of the asymmetric one-express d=8 bond.

Recreates the transitions without importing candidate_checks/bond8.py.
Uses no floating arithmetic or third-party libraries.
"""
from itertools import product
import json
from pathlib import Path


LET = ("L0", "L1", "R0", "R1", "W", "A", "B", "XA")
HEADS = ("W", "A", "B", "XA")
Q = dict(zip(LET, (0, 2, 0, 2, 0, -1, 1, -1)))


def labels(word):
    return (
        tuple(int(a.startswith("L") and b.startswith("R")) for a,b in zip(word[:-1],word[1:])),
        tuple(int(not a.startswith("L") and not b.startswith("R")) for a,b in zip(word[:-1],word[1:])),
        sum(Q[x] for x in word), sum(x in HEADS for x in word),
    )


def run():
    rules=[]
    for bit,head in product((0,1),HEADS):
        rules.append(((head,f"R{bit}"),(f"L{bit}",head)))
    for y in ("R0","R1")+HEADS:rules.append(((y,"A"),(y,"XA")))
    for y in ("L0","L1")+HEADS:rules.append((("A",y),("XA",y)))
    rules.extend([(("W","W"),("XA","B")),(("W","W"),("B","A")),(("A","R1"),("B","R0"))])
    assert len(rules)==23
    tests=0
    for before,after in rules:
        for inp,out in ((before,after),(after,before)):
            for left,right in product(LET,repeat=2):
                assert labels((left,)+inp+(right,))==labels((left,)+out+(right,))
                tests+=1
    return dict(physical_d=8,directed_rules_before_adjoint=len(rules),
                directed_offdiagonal_matrix_units=2*len(rules),exact_contexts=tests,
                violations=0,
                invariants=["every LR indicator","every boundary projector B_i","Q","head number"],
                scope="Literal local invariants only; no leading-band or CFT conclusion")


if __name__=="__main__":
    result=run()
    out=json.dumps(result,indent=2)+"\n"
    Path(__file__).with_suffix(".json").write_text(out)
    print(out,end="")
