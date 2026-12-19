"""Two real embeddings of the four-spin energy field."""
from flint import fmpz_poly, fmpz_mat
from exchange import arb, arb_mat, basis, points, evaluate
from validate_moves import spin4


def quartic():
    even = [p for p in range(16) if p.bit_count()%2==0]
    h = fmpz_mat(8,8)
    for i,p in enumerate(even):
        h[i,i] = 5*(-1)**(p>>3)-2*(-1)**(p&1)
        for j in range(3):
            q = p^(3<<j)
            h[i,even.index(q)] = (-1)**((p>>j&1)+(p&5).bit_count())*5
    f = fmpz_poly([2116,400,-208,0,1])
    g = fmpz_poly([2116,-400,-208,0,1])
    assert h.charpoly()==f*g
    assert f.factor()==(1,[(f,1)])
    for k in (0,3,5):
        z = 5*spin4(k)[1]
        assert (z**4-208*z*z+400*z+2116).contains(0)
        assert not (z**4-208*z*z-400*z+2116).contains(0)
        print("level",k,"root",z)


def verify(table,level,left,right,low,high,N=64):
    for i in range(N):
        x = left+(right-left)*arb(2*i+1,1)/(2*N)
        for j in range(N):
            y = low+(high-low)*arb(2*j+1,1)/(2*N)
            a,b,c,d,f = (arb_mat([basis(x,y)])*table).tolist()[0]
            R = 4*(d*f-a*c)
            if level==3:
                assert b*b<R and R<(a-c)**2, (level,x,y,b,R,a-c)
            else:
                assert level==5 and R<0, (level,x,y,R)
    print("level",level,"box",left,right,low,high,N*N,"checks passed")


def validate(level):
    inv = arb_mat([basis(x,y) for x,y in points]).inv()
    table = inv*arb_mat([evaluate(x,y,level) for x,y in points])
    for i in range(9):
        print("level",level,"row",i,*(table[i,j].str(9) for j in range(5)))
    verify(table,level,-arb(1)/2,arb(1)/2,arb(9)/5,2)
    verify(table,level,arb(7)/8,arb(17)/16,arb(31)/16,arb(65)/32)


if __name__=="__main__":
    quartic()
    for k in (3,5):
        validate(k)
