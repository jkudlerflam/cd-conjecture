"""Static certificates with only two diagonal boundary fields."""
import certificate as wall
from flint import arb


def check(b,d,windows,M):
    wall.a,wall.b,wall.c,wall.d = arb(0),b,arb(0),d
    wall.A,wall.B,wall.C,wall.D = arb(0),b*b,arb(0),d*d
    # The end Majoranas in the extended path are now decoupled.
    h = wall.acb_mat(6,6)
    for i,x in enumerate([b,1,1,1,d]):
        h[i,i+1],h[i+1,i] = x,x
    S4 = sum(abs(x.real) for x in h.eig(algorithm="rump"))/2-4*wall.rate
    S = S4-wall.correction(4)
    gain = [arb(0),abs(b-d)-wall.rate,((b+d)**2+1).sqrt()-2*wall.rate]
    gain.extend(S+wall.correction(m) for m in range(3,M+1))
    print("b,d",float(b),float(d),"M",M,"surface",S)
    for n,left,right in windows:
        for price in (left,right):
            mu = arb(price)
            k = (gain[n]-wall.rate-mu)/(n+1)
            assert k>0
            costs = [gain[n]-gain[m]+(m-n)*k for m in range(M+1) if m!=n]
            far = gain[n]-S-1/(3*arb(M))+(M+1-n)*k
            bound = min([k,far]+costs)
            print(n,price,"minimum bound %.9g"%float(bound))
            assert all(z>arb(1)/10**7 for z in [k,far]+costs)


if __name__=="__main__":
    check(arb(1),arb(1)/2,[(4,"-0.11","-0.105")],250)
    check(arb(1),arb(2)/5,[(4,"-0.20","-0.187"),(6,"-0.186","-0.181"),
                             (8,"-0.18","-0.1793")],400)
    check(arb(3)/4,arb(1)/4,[(12,"-0.486","-0.485"),(14,"-0.4845","-0.4835"),
                                 (20,"-0.4816","-0.4812")],600)
    check(arb(61)/100,arb(19)/100,[(40,"-0.62084","-0.62077")],1200)
