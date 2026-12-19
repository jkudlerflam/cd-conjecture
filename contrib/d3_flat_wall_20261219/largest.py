"""All-layout fixed-parameter certificates near the largest qutrit sample."""
import certificate as wall
from flint import arb


def setup(integers, denominator):
    fields = [arb(i)/denominator for i in integers]
    wall.a,wall.b,wall.c,wall.d = fields
    wall.A,wall.B,wall.C,wall.D = (x*x for x in fields)


def check(n,limit,prices,slack):
    I = [None]*3+[wall.correction(m) for m in range(3,limit+1)]
    a,b,c,d = wall.a,wall.b,wall.c,wall.d
    S = wall.path(4)-I[4]
    for m in (3,5,6,7,8,9,10,20):
        assert (wall.path(m)-S-I[m]).contains(0)
    I[:3] = [x-S for x in (0,(a*a+c*c+(b-d)**2).sqrt()-wall.rate,wall.spin2())]
    print("n",n,"qubits",n//2-2,"surface",S,"I(n)",I[n],flush=True)
    print("zero-slope price",S+I[n]-wall.rate,"limit",limit,flush=True)
    for mu in prices:
        k = (S+I[n]-wall.rate-arb(mu))/(n+1)
        gaps = [(I[n]-v+(m-n)*k)/abs(m-n) if m!=n else arb(1)
                for m,v in enumerate(I)]
        near = sorted(range(len(gaps)),key=lambda m:float(gaps[m]))[:3]
        print("price",mu,"slope",k,"closest per displacement",flush=True)
        for m in near:
            print(" ",m,gaps[m],flush=True)
        assert k>slack
        assert all(g>slack for g in gaps)
        assert I[n]>arb(1)/(3*limit)
    print("all strict tests passed at margin",slack)


if __name__=="__main__":
    setup([329077,3021945,180373,5482501],10**7)
    check(1378,5400,["-0.5946195090","-0.5946195073"],arb(2)/10**13)
