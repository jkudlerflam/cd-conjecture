"""Interval verification for two boxes of the mobile qutrit bond."""
from exchange import arb, arb_mat, basis, rows

table = arb_mat([[arb(v,1)/1000 for v in row] for row in rows])


def coeff(x,y):
    return list((arb_mat([basis(x,y)])*table).tolist()[0])


def check(x,y):
    a,b,c,d,f = coeff(x,y)
    R = 4*(d*f-a*c)
    m = a-c
    assert abs(m)>abs(b) and R>m*m+b*b and d+f<0, (x,y,m,b,R-m*m-b*b)
    speed = 2*((R-b*b)*(R-m*m)).sqrt()/abs(d+f)
    return speed


def jacobian(x,y):
    a,b,c,d,f = coeff(x,y)
    R = 4*(d*f-a*c)
    m = a-c
    r = x*x+y*y

    def diff(row):
        A,B,C,D,F = (arb_mat([row])*table).tolist()[0]
        dR = 4*(D*f+d*F-A*c-a*C)
        return ((2*b*B*R-b*b*dR)/R**2,
                (2*m*(A-C)*R-m*m*dR)/R**2)

    u,v = diff([0,1,0,2*x,0,y,r+2*x*x,2*x*y,4*x*r])
    w,z = diff([0,0,1,0,2*y,x,2*x*y,r+2*y*y,4*y*r])
    return u*z-v*w


def rectangle(left,right,low,high,N):
    speeds = []
    for i in range(N):
        x = left+(right-left)*arb(2*i+1,1)/(2*N)
        for j in range(N):
            y = low+(high-low)*arb(2*j+1,1)/(2*N)
            speeds.append(check(x,y))
    print("box",left,right,low,high,"grid",N,
          "speed limits",min(float(s.lower()) for s in speeds),
          max(float(s.upper()) for s in speeds))
    assert all(100<s and s<1200 for s in speeds)


if __name__=="__main__":
    for x in [0,1]:
        print("hop",x,"+ 2i")
        print("A B C D F",*coeff(x,2))
        v = check(x,2)
        print("speed",v)
        assert (957<v and v<959) if x==0 else (587<v and v<593)
    J = jacobian(1,2)
    print("Jacobian at 1 + 2i",J)
    assert arb("0.022")<J and J<arb("0.024")
    rectangle(-arb(1)/2,arb(1)/2,arb(9)/5,2,64)
    rectangle(arb(7)/8,arb(17)/16,arb(31)/16,arb(65)/32,64)
