"""Family with ordinary hops and guard-dependent cancellation. Standard library."""

from itertools import product
from cmath import sqrt

D = "01"
C = "BA"


def tables(r, a=1/8, b_right=1/8, x=2, bb=None, aa=None, e=1/2, f=1/2):
    dl = {"0": 1/r, "1": r, "A": e, "B": a}
    dr = {"0": 1/r, "1": r, "B": f, "A": b_right}
    sigma = r + 1/r
    delta = r - 1/r
    H = .5
    Q = 1 + a*sigma + a*a
    P = 1 + b_right*sigma + b_right*b_right
    z = H*Q/x
    chi = (x-a-1j)/(z-a+1j)
    b = b_right-1j
    k = b + chi*b.conjugate()
    disc = sqrt(k*k - 2*chi*P)
    u = min(((-k+disc)/2, (-k-disc)/2), key=abs)
    y = u + b
    w = (H*P/u).conjugate() + b
    left = {"0": (1/r+1j,)*2, "1": (r+1j,)*2, "B": (x, z.conjugate()), "A": (0, 0)}
    right = {"0": (0, 0), "1": (0, 0), "B": (0, 0), "A": (y, w)}
    ell = {"0": H/r, "1": H*r, "B": H*a}
    rho = {"0": H*r, "1": H/r, "A": H*(sigma-b_right)+y+w.conjugate()}
    scale = {"B": P/(4*(H*P-abs(u)**2)), "A": 1/(4*(H-abs(z)**2/Q))}
    for i, j in product(D+"B", D+"A"):
        v = [(left[i][k]+right[j][k]) for k in range(2)]
        assert abs(v[0]*v[1].conjugate()/(dl[i]+dr[j]) - ell[i]-rho[j]) < 1e-13

    def h(ijk):
        i, s, j = ijk
        k = C.index(s)
        u = abs(left[i][k]+right[j][k])**2/(dl[i]+dr[j])
        return scale[s]*((ell[i] if i in D else 0)+(rho[j] if j in D else 0)-u)

    assert abs(h("0BA") - h("1BA") - delta/4) < 1e-13
    assert abs(h("BA0") - h("BA1") - delta/4) < 1e-13
    if bb is None:
        bb = 2-1/(4*r)
    if aa is None:
        aa = 1/(a+b_right)-1/(2*r)-bb
    p = {"BA": 1/(2*r)-h("1BA")-h("BA1"),
         "BB": bb+h("1BA")-h("0BB")-h("BBA"),
         "AA": aa+h("BA1")-h("AA1")-h("BAA")}

    def cost(letters):
        value = 0
        for i in range(1, len(letters)-1):
            value += h(letters[i-1:i+2]) + p.get(letters[i:i+2], 0)
            if letters[i:i+2] == "BA":
                value -= 1/(dl[letters[i-1]] + dr[letters[i+2]])
        return value

    def vertex(i, s, j):
        k = C.index(s)
        return (left[i][k] + right[j][k])/(dl[i]+dr[j])

    vertex.root = u
    vertex.weights = {s: sqrt(a).real for s, a in scale.items()}
    return cost, h, p, vertex


def amplitude(vertex, x, s, i, j, t, y):
    # Each run through the auxiliary W contributes also to other rows.
    # Check a matrix unit s i -> j t in isolation, including this spillover.
    m = (1+1j)/2
    c = vertex.weights
    left = c["A"]*(vertex("B", "A", "1")-m)
    right = c["B"]*(vertex("1", "B", "A")-m).conjugate()
    for a, b in product(C, repeat=2):
        la = int(s == "A" and b == t)/left
        rb = int(t == "B" and a == s)/right
        direct = (a == s and t == b) + la*c[a]*m + rb*c[b]*m.conjugate()
        value = direct - la*c[a]*vertex(x, a, i) - rb*c[b]*vertex(j, b, y).conjugate()
        if (s, t) == (a, b):
            result = value
        elif x in D and y in D and i in D and j in D:
            # Only exact at the limiting value.
            if vertex("0", "A", "0") == m:
                assert abs(value) < 1e-13
    return result


def permitted(x):
    if all(s in C for s in x):
        return False
    for i, s in enumerate(x):
        if s not in D:
            continue
        sub = x[i:] + x[:i] + s
        j = 1
        while sub[j] in C:
            j += 1
        if j > 2 and sub[:j+1] not in ("0BA0", "1BA1", "0BBAA1"):
            return False
    return True


def test_masks():
    vertex = tables(1)[3]
    print("length   orbits    legal-hops   blocked    double-read")
    for n in range(4, 10):
        count = free = stopped = double = 0
        for xs in product(D+C, repeat=n):
            x = "".join(xs)
            if any(x[i:]+x[:i] < x for i in range(1, n)) or not permitted(x):
                continue
            count += 1
            for i in range(n):
                u = x[i:] + x[:i]
                if u[0] not in C or u[1] not in D:
                    continue
                for s, bit in ((u[0], u[1]), ("B" if u[0] == "A" else "A",
                                             "1" if u[1] == "0" else "0")):
                    y = bit + s + u[2:]
                    if not permitted(y):
                        continue
                    v = amplitude(vertex, u[-1], u[0], u[1], bit, s, u[2])
                    # Compute the two run predicates directly.
                    masks = int(u[-1] in C) + int(u[2] in C)
                    assert abs(v-(1-masks)) < 1e-13, (u, y, v, masks)
                    if masks == 2:
                        assert (u[0], s) == ("A", "B")
                        double += 1
                    elif masks == 1:
                        stopped += 1
                    else:
                        free += 1
        print(f"{n:6} {count:8} {free:13} {stopped:9} {double:14}")


if __name__ == "__main__":
    print("r  mixed-record  wrong-left  wrong-right  other-min  hop-error")
    for r in (1.1, 1.03, 1.01, 1.001, 1.0001, 1):
        run, h, p, v = tables(r)
        other = [p[s+s]+h(s*3) for s in C]
        for i, j in product(D, repeat=2):
            for u in ("B", "A", "BB", "AA", "BA", "BBA", "BAA", "BBAA"):
                val = run(i+u+j)
                if u in ("B", "A") or (u == "BA" and i == j) or i+u+j == "0BBAA1":
                    assert abs(val) < 1e-12
                elif u not in ("BA", "BBAA"):
                    other.append(val)
                elif r > 1:
                    assert val > 0
        err = max(abs(amplitude(v, i, s, bit, bit, s, j) - 1)
                  for i, s, j, bit in product(D, C, D, D))
        print(f'{r:.4f} {run("0BA1"):12.6g} {run("1BBAA1"):11.6g} '
              f'{run("0BBAA0"):11.6g} {min(other):10.6g} {err:11.6g}')
    test_masks()
