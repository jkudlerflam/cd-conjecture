"""Fixed integer witnesses for three-body binding without pair binding."""
from flint import arb, acb, ctx

ctx.prec = 140


def test(t,h,s,grid,c,margin):
    t,h,s = arb(t),arb(h),arb(s)
    S = (1-t*t).sqrt()
    k = acb(-t,-S)
    b = acb((1-s*s).sqrt(),s)**2
    phase = k*b
    hop = acb(t*(4+h),-h*S)
    rows = [(arb(i)*x/100,arb(j)*y/100)
            for i in grid for j in grid
            for x,y in [(b,phase/k**2),(b,k),(phase*k,k)]]
    assert len(c)==len(rows)
    terms = [(z,w,acb(a,d)) for (z,w),(a,d) in zip(rows,c)]
    assert all(abs(z)<1 and abs(w)<1 for z,w,_ in terms)
    norm, energy = arb(0), arb(0)
    for z,w,v in terms:
        for Z,W,V in terms:
            r,l = z.conjugate()*Z,w.conjugate()*W
            g = v.conjugate()*V/((1-r)*(1-l))
            norm += g.real
            f = (phase*z.conjugate(),Z*w.conjugate(),W)
            a = 2*sum(x*(hop+x) for x in f)
            a -= (1-r)*(2+2*r/3)+(1-l)*(2+2*l/3)
            energy += (g*a).real
    assert norm>0
    gap = 3*(-2-4*t*t-2*h)-energy/norm
    print("t, h, trimer margin",float(t),float(h),float(gap))
    assert gap>arb(margin)


if __name__ == "__main__":
    test("0.25","0.00532","0.0004",[99,95,90],[
        (-5882,-5221),(-15833,3130),(-4432,6530),
        (441577,353048),(556797,-111644),(4314,-5292),
        (35334,36471),(53051,-19062),(712,-699),
        (5063,4440),(557432,-109273),(265640,-498982),
        (-405581,-318753),(-980915,194436),(-249189,451723),
        (60751,64490),(46593,6384),(10477,-32694),
        (1233,-25),(56100,-2670),(27546,-42527),
        (20909,27622),(40760,-23784),(25887,-85925),
        (-34191,-70597),(-112994,22613),(-5663,77810)
    ],"0.00012")
    test("0.6","0.075","0.019",[95,73,50],[
        (-13538,49750),(87407,56018),(6125,-52066),
        (-591609,806225),(839611,421396),(-31613,51888),
        (255960,-300862),(-355047,-139110),(18752,-15775),
        (4872,-58853),(767012,515069),(367151,-906199),
        (-273447,-132809),(-625290,-373230),(-341886,-179157),
        (-216782,337992),(394044,281178),(143464,434587),
        (1102,20584),(-309708,-210909),(-28395,382505),
        (423826,-152738),(447554,224336),(259552,-398920),
        (99056,-154062),(-581432,-353504),(-155014,202621)
    ],"0.0059")
