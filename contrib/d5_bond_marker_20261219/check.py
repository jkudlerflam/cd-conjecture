"""Independent cyclic word test of the two elimination steps. Standard library."""
from itertools import product
from functools import lru_cache

D = "01"
C = "AB"
BLOCKS = {"A", "B", "BA", "BBAA"}


def pairs(x):
    for i in range(len(x)):
        yield i, x[i] + x[(i + 1) % len(x)]


def put(x, i, ab):
    a = list(x)
    a[i] = ab[0]
    a[(i+1) % len(a)] = ab[1]
    return "".join(a)


def count(x, y):
    z = x + x[:len(y)-1]
    return sum(z.startswith(y, i) for i in range(len(x)))


def regular(x):
    i = next((i for i,b in enumerate(x) if b in D), None)
    if i is None:
        return False
    z = x[i:] + x[:i]
    return all(s in BLOCKS for s in z.replace("1","0").split("0") if s)


def permitted(x):
    return regular(x) and not any(count(x, "B"+d+"A") for d in D)


def w_returns(x):
    # Pair field costs in thirds, shifts in units of 1/120.
    images = {}
    for i, p in pairs(x):
        if p in ("BA", "B0", "0A"):
            y = put(x, i, {"BA":"WW", "B0":"BW", "0A":"WA"}[p])
            images[y] = images.get(y,0) + (-1 if p == "0A" else 1)
    pair = 60*count(x,"BA")+15*(count(x,"BB")+count(x,"AA"))
    bit = 180*(count(x,"B0")+count(x,"0A"))
    for y, a in images.items():
        h = 3*y.count("W") - count(y,"BW") - count(y,"WA")
        assert h > 0 and 360 % h == 0
        cost = a*a*(360//h)
        if y.count("W") == 2:
            pair -= cost
        else:
            bit -= cost
    return pair, bit


@lru_cache(maxsize=32768)
def charge(x):
    r = 60*count(x,"BA")+15*(count(x,"BB")+count(x,"AA"))
    for i,p in pairs(x):
        if p == "BA":
            r -= (60,72,90)[(x[i-1]=="B")+(x[(i+2)%len(x)]=="A")]
    return r


def second(x):
    for i, p in pairs(x):
        if p in ("B1","AA"):
            yield put(x, i, "B1" if p == "AA" else "AA")


def walks(x):
    for i,p in pairs(x):
        if (p[0] in C) != (p[1] in C):
            yield put(x,i,p[::-1])


def mask(x):
    return [(i,p) for i,p in pairs(x) if all(a in C for a in p)]


def test(n):
    size = low = clear = steps = hops = 0
    for w in product("01AB",repeat=n):
        i = min(range(n), key=lambda i: w[i:] + w[:i])
        if i:
            continue
        x = "".join(w)
        size += 1
        m,b = w_returns(x)
        assert m == charge(x) >= 0 and b == 360*count(x,"B0A"), x
        assert (not m and not count(x,"AB")) == regular(x), x
        if not regular(x):
            continue
        low += 1
        rem = 2*count(x,"B1") + count(x,"AA")
        for y in second(x):
            h = charge(y)
            assert h in (15,30), (x,y,h)
            out = [z for z in second(y) if regular(z)]
            assert out == [x], (x,y,out)
            rem -= 30//h
            steps += 1
        assert rem == count(x,"B1A"), (x,rem)
        if not permitted(x):
            continue
        clear += 1
        for y in walks(x):
            if permitted(y):
                hops += 1
                assert mask(x) == mask(y), (x,y)
    print(n,size,low,clear,steps,hops)


if __name__ == "__main__":
    print("L necklaces regular clear virtual walks")
    for length in range(5,10):
        test(length)
