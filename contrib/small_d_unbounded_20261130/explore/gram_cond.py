import mpmath as mp, sys
mp.mp.dps = 80
def gram(n, Delta, w=1):
    N = n; m = n-1
    h = mp.matrix(N, N)
    for x in range(N):
        h[x, x] = Delta
        if x+1 < N: h[x, x+1] = h[x+1, x] = -w
    eps, phi = mp.eigsy(h)
    den = lambda a, b: 1/(eps[a]+eps[b])
    # X[p][q]
    X = [[mp.fsum(phi[p, a]*phi[0, a]*phi[q, b]*phi[0, b]*den(a, b) for a in range(N) for b in range(N)) for q in range(N)] for p in range(N)]
    G = mp.matrix(m, m)
    for i in range(m):
        a = i+1
        ua = [mp.fsum(phi[q, d]*X[a][q] for q in range(N)) for d in range(N)]
        # (RU)[p][b_node] needed only at q=b nodes
        for j in range(m):
            b = j+1
            # sum_p RU[p,b]*X[p][b], RU[p,b]=sum_cd phi[p,c]phi[a,c]phi[b,d]ua[d]/(eps_c+eps_d)
            col = [mp.fsum(phi[p, c]*X[p][b] for p in range(N)) for c in range(N)]
            G[i, j] = 2*mp.fsum(col[c]*phi[a, c]*phi[b, d]*ua[d]*den(c, d) for c in range(N) for d in range(N))
    return G
for n in (4, 6, 8, 10):
    thr = 2*mp.cos(mp.pi/(n+1))
    out = []
    for x in (0.02, 0.1, 0.3, 1.0, 3.0):
        Delta = thr + x
        G = gram(n, Delta); ev = mp.eigsy(G, eigvals_only=True)
        ev = sorted([e for e in ev])
        out.append((x, mp.nstr(ev[-1]/ev[0], 4), mp.nstr(ev[0], 3)))
    print(n, 'threshold', mp.nstr(thr, 5), out); sys.stdout.flush()
