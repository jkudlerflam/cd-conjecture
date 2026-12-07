"""Continue four prescribed cosine roots from the bounded-control pole."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize

from pole import FourNodes, PathPole
from partial import candidates
from inverse import literal_diagnostics, operators
from projective import direct_rows, harmonic_branches


def fit_nodes(t, basis, controls, nodes):
    """Newton on the simple ordered energies. Supports only real controls."""
    z = nodes + 1j*np.sqrt(1-nodes**2)
    walks = z[:, None, None]*t + z.conj()[:, None, None]*t.T
    gens = basis[:4]
    x = controls.copy()
    step = 0.0
    for _ in range(20):
        e, v = np.linalg.eigh(walks + np.einsum('a,aij->ij', x, gens))
        row = np.arange(len(nodes))
        col = np.argmin(abs(e), axis=1)
        value = e[row, col]
        modes = v[row, :, col]
        jac = np.einsum('qi,aij,qj->qa', modes.conj(), gens, modes).real
        correction = np.linalg.solve(jac, value)
        step = max(abs(correction))
        if step < 2e-12 and max(abs(value)) < 3e-16:
            break
        x -= correction
        if max(abs(x)) > 1:
            raise ValueError('large Newton step')
    if step > 3e-9:
        raise ValueError('unresolved node correction')
    return x, step


def cosine_roots(t, onsite):
    """Bloch companion pencil; the reciprocal pair maps to one cosine."""
    n = len(t)
    eye, zero = np.eye(n), np.zeros((n,n))
    x = np.block([[-onsite, -t.T], [eye, zero]])
    y = linalg.block_diag(t,eye)
    eig = linalg.eigvals(x,y)
    cosines = []
    for v in eig:
        if not np.isfinite(v):
            continue
        if abs(v) > 1+5e-7 or abs(abs(v)-1) < 5e-7 and v.imag >= 0:
            cosines.append((v+1/v)/2)
    return sorted(cosines, key=lambda v: abs(v))


def nearest_residual(p, gap, controls, nodes):
    t,b,_ = p.finite(gap)
    roots = cosine_roots(t,np.einsum('a,aij->ij',controls,b[:4]))
    for node in nodes:
        j = np.argmin(abs(np.array(roots)-node))
        if abs(roots[j]-node) > .002:
            raise ValueError(f'node missing at gap {gap}')
        roots.pop(j)
    return min(roots,key=abs)


def endpoint_contact(p, seed, nodes, endpoint, bracket):
    """Solve for a real grid endpoint crossing while retuning the four nodes."""
    def signed(gap):
        t,b,_ = p.finite(gap)
        co,_ = fit_nodes(t,b,seed,nodes)
        return np.linalg.det(np.einsum('a,aij->ij',co,b[:4])+endpoint*(t+t.T)).real
    gap = optimize.brentq(signed,*bracket,xtol=2e-20)
    checks = []
    for factor in (.994,1.006):
        t,b,_ = p.finite(factor*gap)
        co,_ = fit_nodes(t,b,seed,nodes)
        roots = nearest_residual(p,factor*gap,co,nodes)
        checks.append(dict(gap=factor*gap, fifth_cosine=roots.real))
    return dict(gap=gap, endpoint=endpoint, bracket_checks=checks)


def fixed_mu(p, predicted, gap, mu, nodes):
    """Pass a turning point in gap by continuing in the physical common field."""
    v = np.r_[predicted[1:],np.log(gap)]
    z = nodes+1j*np.sqrt(1-nodes**2)
    def matrix(d,co):
        t,b,_ = p.finite(d)
        return (z[:,None,None]*t+z.conj()[:,None,None]*t.T+
                np.einsum('a,aij->ij',co,b[:4])),b
    for _ in range(25):
        d = np.exp(v[3])
        co = np.r_[mu,v[:3]]
        h,b = matrix(d,co)
        dh = (matrix(d*np.exp(1e-5),co)[0]-matrix(d*np.exp(-1e-5),co)[0])/(2e-5)
        eig,vectors = np.linalg.eigh(h)
        col = np.argmin(abs(eig),axis=1)
        r = np.arange(len(nodes))
        y = vectors[r,:,col]
        grads = np.einsum('qi,aij,qj->qa',y.conj(),b[1:4],y).real
        dgap = np.einsum('qi,qij,qj->q',y.conj(),dh,y).real
        correction = np.linalg.solve(np.column_stack((grads,dgap)),eig[r,col])
        if (max(abs(correction[:3])) < 1e-10 and abs(correction[3]) < 2e-8
                and max(abs(eig[r,col])) < 3e-16):
            return co,d
        if abs(correction[3]) > 1.5 or max(abs(correction[:3])) > .1:
            raise ValueError('retry with a smaller continuation step')
        v -= correction
    raise ValueError('fixed-field corrector did not converge')


def through_fold(p, seed, nodes):
    """Check for a returning pocket past the first maximum in positive gap."""
    d = 0.
    step = 1e-9
    x = seed.copy()
    while d < 2e-7:
        following = d+step
        t,b,_ = p.finite(following)
        try:
            y,_ = fit_nodes(t,b,x,nodes)
        except (ValueError,np.linalg.LinAlgError):
            step /= 2
            if step < 1e-14:
                raise ValueError('initial positive-gap trace stopped')
            continue
        x,d = y,following
        step = min(step*1.18,max(.11*d,1e-9))
    step = .00001
    previous = None
    path = []
    for _ in range(240):
        prediction, predicted_gap = x,d
        if previous is not None:
            old,old_gap = previous
            rate = step/(x[0]-old[0])
            prediction = x+(x-old)*rate
            predicted_gap = d*np.exp(np.clip(np.log(d/old_gap)*rate,-1.,1.))
        try:
            y,e = fixed_mu(p,prediction,predicted_gap,x[0]+step,nodes)
        except (ValueError,np.linalg.LinAlgError):
            step /= 2
            if step < 1e-9:
                break
            continue
        previous = x,d
        x,d = y,e
        step = min(step*1.24,.0004)
        fifth = nearest_residual(p,d,x,nodes)
        path.append(dict(mu=x[0],gap=d, nearest_residual_modulus=abs(fifth)))
        if x[0] > .04:
            break
    if not path:
        raise ValueError('empty continuation')
    return dict(points=len(path), first=path[0], last=path[-1],
                largest_gap=max(path,key=lambda r:r['gap']),
                smallest_remaining_modulus=min(q['nearest_residual_modulus'] for q in path))


def finite_witness(p, name):
    source = json.loads(Path(__file__).with_name(name).read_text())
    re = [float(source['mu']),float(source['eta']),
          float(source['kappaL'][0]),float(source['kappaR'][0])]
    im = [float(source['kappaL'][1]),float(source['kappaR'][1])]
    gap = float(source['mass'])-p.threshold
    t,b,g = p.finite(gap)
    onsite = np.einsum('a,aij->ij',re+im,b)
    crossing = literal_diagnostics(t,onsite,samples=512)
    rates, bands = [],[]
    for k in crossing['roots']:
        z = np.exp(1j*k)
        eig,vec = linalg.eigh(onsite+z*t+z.conj()*t.T)
        j = np.argmin(abs(eig))
        y = vec[:,j]
        slope = np.vdot(y,1j*(z*t-z.conj()*t.T)@y).real
        rates.append(slope/np.linalg.norm(g@y)**2)
        bands.append(int(j+1))
    assert len(rates)==10
    return dict(input=name, gap=gap, count=len(rates), ordered_bands=bands,
                min_pair_chord=crossing['pair_chord'], min_physical_speed=min(map(abs,rates)))


def run():
    p = PathPole(8)
    system = FourNodes(*p.compressed())
    xs,info = candidates(system,837)
    xs = sorted(xs,key=lambda x:x[0])
    nodes = np.cos((2*np.arange(4)+1)*np.pi/8)
    seeds = []
    for x in xs:
        coeff = system.tab @ system.monomials(x)
        co = x*system.scale
        remaining = -coeff[-2]/(2*coeff[-1])
        contact = (1,(6e-11,1.3e-10)) if remaining < 0 else (-1,(4e-9,6e-9))
        seeds.append(dict(controls=co.tolist(), compressed_fifth_cosine=remaining,
                          contact=endpoint_contact(p,co,nodes,*contact)))
    # Independently try suppressing the four highest adjustable harmonics.
    # Six pairs would require |F0/F5|<2 in this particular target system.
    directions,pencils = harmonic_branches(system)
    dc=[]
    for v in directions:
        x,coeff,err = direct_rows(system,v)
        dc.append(dict(controls=(x*system.scale).tolist(), F0_over_F5=coeff[0]/coeff[-1],
                       max_row_scaled_error=err))
    tc,bc = p.compressed()
    scans = []
    for ns in (nodes,np.array([-.98,-.83,.83,.98]),np.array([-.995,-.96,.95,.995])):
        seed,_ = fit_nodes(tc,bc,system.scale*xs[0],ns)
        scans.append(dict(nodes=ns.tolist(),contact=endpoint_contact(p,seed,ns,-1,
                            (3e-9,4.5e-8)),finite_gap_path=through_fold(p,seed,ns)))
    t,b,g = p.finite(.005)
    literal,gen = operators(8,p.threshold+.005)
    check = max(abs(t-g.T@literal@g).max(),abs(b[:4]-g.T@gen@g).max())
    assert check < 1e-12
    return dict(n=8, fixed_cosines=nodes.tolist(), compressed_seeds=seeds,
                projective=info, high_harmonic_pencils=pencils,
                four_high_harmonic_solutions=dc, shifted_node_traces=scans,
                literal_grid_entry_error_at_gap_005=check,
                finite_members=[finite_witness(p,name) for name in
                                ('near_pole_five.json','raised_gap_five.json')])


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, required=True)
    args=ap.parse_args()
    result=run()
    args.output.write_text(json.dumps(result,indent=2)+'\n')
