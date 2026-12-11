# Independent check of antisym Lemma A1: OSR(compression of window op) <= min(D_x, D_y),
# with entangled object states psi_a on O_x (s sites), random Hermitian h on window Lambda.
import numpy as np, itertools
rng=np.random.default_rng(7)
def rand_states(s,n):
    M=rng.normal(size=(4**s,n))+1j*rng.normal(size=(4**s,n)); Q,_=np.linalg.qr(M); return Q  # columns orthonormal
def compress(s,n,jx,jy,gap):
    # chain: [x sites 0..s-1][gap sites][y sites]; window = last jx sites of x + gap + first jy sites of y
    X=rand_states(s,n); Y=rand_states(s,n)
    w=jx+gap+jy; dW=4**w
    h=rng.normal(size=(dW,dW))+1j*rng.normal(size=(dW,dW)); h=h+h.conj().T
    # gap state |0>
    # build tau_x[c,a] on last jx sites: shape (n,n,4^jx,4^jx)
    Xr=X.reshape(4**(s-jx),4**jx,n); Yr=Y.reshape(4**jy,4**(s-jy),n)
    tx=np.einsum('rpa,rqc->capq',Xr,Xr.conj())   # tr over outside: |psi_a><psi_c| reduced: (c,a, p, q) = <p|..|q>
    ty=np.einsum('pra,qrc->capq',Yr,Yr.conj())
    g=np.zeros((4**gap,4**gap)); g[0,0]=1
    hr=h.reshape(4**jx,4**gap,4**jy,4**jx,4**gap,4**jy)
    # M[(c,d),(a,b)] = tr[h (tx[c,a] x g x ty[d,b])] ; tx[c,a] as operator with matrix (p,q)=|p><q|
    M=np.einsum('iujkvl,caki,uv,dblj->cdab',hr,tx,g.T,ty,optimize=True)  # careful transposes: tr(h rho) = sum h[i,k] rho[k,i]
    R=M.transpose(0,2,1,3).reshape(n*n,n*n)
    sv=np.linalg.svd(R,compute_uv=False); rank=(sv>1e-10*sv[0]).sum()
    Dx=np.linalg.matrix_rank(tx.reshape(n*n,-1),tol=1e-10); Dy=np.linalg.matrix_rank(ty.reshape(n*n,-1),tol=1e-10)
    return rank,Dx,Dy
for (s,n,jx,jy,gap) in [(2,16,1,1,1),(2,16,1,2,0),(2,9,1,2,1),(3,20,1,1,1),(3,40,2,1,0),(2,16,2,2,0)]:
    r,Dx,Dy=compress(s,n,jx,jy,gap)
    print(f"s={s} n={n} jx={jx} jy={jy} gap={gap}: OSR={r}  D_x={Dx} D_y={Dy}  bound min={min(Dx,Dy)}  n^2={n*n}  ok={r<=min(Dx,Dy)}")
