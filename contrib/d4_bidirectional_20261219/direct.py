"""Complete two-tape returns in the physical bit basis against the residue formula."""
from bridge import transfer, ctx
from quadratic import np, k, cliff, walk, maps, sandwich


def check(n,h,mass,field,fee=0):
    B, ground = transfer(n,h,mass,field,fee=fee)
    B = np.array(B.tolist(), float)
    walks = [walk(r,np.array(h).reshape(2,2),mass,field,fee) for r in (n-1,n,n+1)]
    e, raw, prefix = walks[1]
    assert abs(e[0]-float(ground)) < 1e-10
    a,b,P = cliff(n)
    db = 2**(n//2)
    W = prefix[:db**2,:db**2].T
    W = W/np.linalg.norm(W[:,0])
    Q = np.linalg.eigh(sum(1j*b[j]@b[j+1] for j in range(n-1)))[1][:,:db]
    frame = raw[:,:db**2]@W@Q
    def parts(left,loss):
        u, V, _ = walks[0 if loss else 2]
        JF = maps(n-int(loss),left)
        if loss:
            JF = JF.transpose(0,2,1)
        J,F = V.T@(JF@frame)
        return u-e[0],J,F

    result = 0
    for loss in (False,True):
        l,J,F = parts(False,loss)
        r,K,G = parts(True,not loss)
        S = k(F,K)+(1j if not loss else -1j)*k(J,G)
        den = (l[:,None]+r).reshape(-1,1)
        assert np.min(den)>0
        result = result+S.conj().T@(S/den)
    predicted = 2j*sum(B[i,j]*k(sandwich(Q,P@a[i]),sandwich(Q,a[j]))
                       for i in range(n) for j in range(n))
    residue = result-predicted
    err = np.linalg.norm(residue-np.eye(db**2)*residue.trace()/db**2)
    assert err < 1e-9*max(1e-4,np.linalg.norm(predicted)), (err,np.linalg.norm(predicted))
    print(n, h, mass, field, fee, "error %.4g interaction norm %.4g"%(err,np.linalg.norm(predicted)))


if __name__=="__main__":
    ctx.prec=448
    for n in (2,4):
        check(n,(-4,2,2,-4),-1,0)
        check(n,(18,10,-4,16),7,1)
        check(n,(-4,2,2,-4),-1,0,4)
        check(n,(18,10,-4,16),7,1,6)
