"""Both wall labels, and the complete two-cell return at positive pin."""
from handoff import k, np, I, X, wall
from ordinary import check, ctx
from reflection import reflected


def lifted(tau, amp):
    a = tau*(1-1j)
    b = amp
    A = np.zeros((4,4), complex)
    B = np.zeros_like(A)
    A[::2,::2] = [[-a-1j*b,a-b], [a-b,a+1j*b]]
    B[2:,::2] = [[a-1j*b,a+b], [a+b,-a+1j*b]]
    alt = -k(I,X)@wall
    G = k(I,A)+k(B,I)

    def entry(old,new):
        return k(I,new.conj()[None,:])@G@k(old[:,None],I)
    F = I[:,1:2]@I[:1]
    assert np.linalg.norm(entry(wall,wall)-np.diag([-tau,1j*tau])) < 1e-13
    assert np.linalg.norm(entry(wall,alt)+1j*amp*F) < 1e-13
    assert np.linalg.norm(entry(alt,wall)-amp*F) < 1e-13


if __name__ == "__main__":
    ctx.prec = 560
    for gap, tau, amp in ((3,0,2),(1,1,0),(2,-2,1),(7,2,-3)):
        lifted(tau,amp)
        for n in (2,4):
            for h,m,v in (((-4,2,2,-4),-1,4),((18,10,-4,16),7,6)):
                check(n,h,m,0,v,-tau,tau,side=(gap,amp))
    for n in (2,4,6,8):
        reflected(n,(-4,2,2,-4),-1,fee=4,tau=-2,side=(3,1))
        print(n,"reflected tests passed")
