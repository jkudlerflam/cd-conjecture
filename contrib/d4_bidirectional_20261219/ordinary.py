"""Pinned one-bit shifts with a diagonal map. Full two-cell check."""
from direct import transfer, ctx, np, k, cliff, walk, maps, sandwich
from handoff import wall


def physical(t0, t1):
    O = wall.reshape(2, 2)
    A = np.diag([t0, 1j*t1])
    W = np.zeros((4, 4), dtype=complex)
    W[0] = (4*O.conj().T@A).reshape(-1)
    M = k(np.eye(2), wall[None,:].conj())@k(np.eye(2), W)@k(wall[:,None],np.eye(2))
    assert np.linalg.norm(M-A)<1e-14


def check(n, h, mass, field, fee, t0, t1, *, side=None, spectator=None):
    physical(t0, t1)
    B, ground = transfer(n, h, mass, field, fee=fee, mix=(t1,-t0))
    if side is not None:
        gap, amp = side
        B += transfer(n, h, mass, field, fee=fee, mix=(amp,amp), pin_gap=gap)[0]
    B = np.array(B.tolist(), float)
    walks = [walk(r,np.array(h).reshape(2,2),mass,field,fee) for r in (n-1,n,n+1)]
    e, raw, prefix = walks[1]
    assert abs(e[0]-float(ground))<1e-10
    a,b,P = cliff(n)
    db = 2**(n//2)
    W = prefix[:db**2,:db**2].T
    W = W/np.linalg.norm(W[:,0])
    if spectator is None:
        Q = np.linalg.eigh(sum(1j*b[j]@b[j+1] for j in range(n-1)))[1][:,:db]
    else:
        Q = spectator(n, e, raw, W, b)
    frame = raw[:,:db**2]@W@Q

    def parts(left,loss):
        u, V, _ = walks[0 if loss else 2]
        J,F = maps(n-int(loss),left)
        bit = 1 if left else 2**(n-int(loss))
        opposite = J[np.arange(J.shape[0])^bit]
        J0,J1 = (J,opposite) if left else (opposite,J)
        ops = np.array([J0,J1,F])
        if loss:
            ops = ops.transpose(0,2,1)
        return (u-e[0],*(V.T@(ops@frame)))

    result = 0
    for loss in (False,True):
        l,R0,R1,F = parts(False,loss)
        r,L0,L1,G = parts(True,not loss)
        phase = -1j if loss else 1j
        S = k(F,L0)+phase*k(R1,G)+t0*k(R0,L0)+phase*t1*k(R1,L1)
        den = (l[:,None]+r).reshape(-1,1)
        assert den.min()>0
        result += S.conj().T@(S/den)
        if side is not None:
            T = ((-1j*k(R0,G)+amp*k(R1,L0)) if loss
                 else (-k(F,L1)-1j*amp*k(R1,L0)))
            result += T.conj().T@(T/(den+gap))
    result -= np.eye(len(result))*result.trace()/len(result)
    predicted = 2j*sum(B[i,j]*k(sandwich(Q,P@a[i]),sandwich(Q,a[j]))
                       for i in range(n) for j in range(n))
    err = np.linalg.norm(result-predicted)
    assert err<1e-10
    print(n, h, field, fee, t0, t1, side, "error %.3g"%err)


if __name__ == "__main__":
    ctx.prec = 560
    for n in (2,4):
        for t0,t1 in ((1,-1), (2,1), (0,1)):
            check(n, (-4,2,2,-4), -1, 0, 4, t0, t1)
            check(n, (18,10,-4,16), 7, 1, 6, t0, t1)
