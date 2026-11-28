"""Finite-order physical chiral and Hartree-Fock contractions.

All pair tensors use restricted ordered orbital pairs i<j,k<l:
U_ij,kl c_i^dagger c_j^dagger c_l c_k. There is no extra factor 1/4.
Hartree-Fock data are a first-order self-energy diagnostic, not an RG theorem.
"""
from itertools import combinations
import numpy as np
import scipy.linalg as la
from matching import from_record, matrix_record, physical_fermi_data


def hermitian(A):
    return (A+A.conj().T)/2


def bond_symbol(h, n, F=None):
    """A translational sum over bonds, plus a one-cell field exactly once."""
    T = h[:n,n:]
    M = hermitian(h[:n,:n]+h[n:,n:])
    F = np.zeros((n,n)) if F is None else F
    return T, M, F


def evaluate_symbol(T,M,F,k):
    return T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M+F


def complementary_quartets(fermi):
    """Nontrivial all-distinct marginal quartics for four chiral branches."""
    assert len(fermi['roots'])==4
    ks=np.array([row['k'] for row in fermi['roots']])
    rows=[]
    for first,second in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
        signed=float(np.angle(np.exp(1j*(sum(ks[list(first)])-sum(ks[list(second)])))))
        rows.append({'first_pair':first,'second_pair':second,
                     'signed_mismatch':signed,'absolute_mismatch':abs(signed)})
    return sorted(rows,key=lambda row:row['absolute_mismatch'])


def free_bond_density(T,M,F,fermi,order=128):
    """Return <c_p^dagger c_q> for the two-cell orbital basis.

    Integrate separately between every Fermi point. Smooth quadrature
    convergence is checked by comparing two values of order in the caller.
    """
    n=len(T)
    # The D=8 symbol has narrow avoided crossings near +/-pi/2 even
    # though its Fermi roots are far from these points. Splitting only
    # at the Fermi roots misses their rapid eigenvector rotation.
    # These additional deterministic panels are cheap for the 2x2
    # diagnostic and are checked by 128/256-node convergence below.
    extra=[center+offset for center in (-np.pi/2,np.pi/2)
           for offset in (-.1,-.01,-.001,0.,.001,.01,.1)]
    cuts=sorted(set([-np.pi]+[row['k'] for row in fermi['roots']]+extra+[np.pi]))
    nodes,weights=np.polynomial.legendre.leggauss(order)
    density=np.zeros((2*n,2*n),complex)
    cells=np.repeat(np.arange(2),n)
    orbitals=np.tile(np.arange(n),2)
    for left,right in zip(cuts,cuts[1:]):
        for z,weight in zip(nodes,weights):
            k=(left+right)/2+(right-left)*z/2
            energies,vectors=la.eigh(evaluate_symbol(T,M,F,k))
            occupied=vectors[:,energies<0]
            projector=occupied@occupied.conj().T
            density+=(weight*(right-left)/(4*np.pi)
                      *np.exp(1j*k*(cells[None,:]-cells[:,None]))
                      *projector[np.ix_(orbitals,orbitals)].T)
    return hermitian(density)


def hartree_fock_bond(U,density):
    """Wick contraction retaining direct and exchange terms."""
    pairs=list(combinations(range(len(density)),2))
    h=np.zeros_like(density)
    for a,(i,j) in enumerate(pairs):
        for b,(k,l) in enumerate(pairs):
            value=U[a,b]
            h[i,k]+=value*density[j,l]
            h[j,l]+=value*density[i,k]
            h[i,l]-=value*density[j,k]
            h[j,k]-=value*density[i,l]
    return hermitian(h)


def chiral_projection(U,fermi,n):
    orbital_pairs=list(combinations(range(2*n),2))
    branch_pairs=list(combinations(range(2*n),2))
    vectors=np.column_stack([np.tile(from_record(row['eigenvector']),2)
                             *np.exp(1j*row['k']*np.repeat(np.arange(2),n))
                             for row in fermi['roots']])
    wedge=np.array([[vectors[i,a]*vectors[j,b]-vectors[i,b]*vectors[j,a]
                     for (a,b) in branch_pairs] for (i,j) in orbital_pairs])
    Gamma=hermitian(wedge.conj().T@U@wedge)
    slopes=np.array([row['slope'] for row in fermi['roots']])
    E=np.zeros((2*n,2*n))
    for r,(a,b) in enumerate(branch_pairs):
        E[a,b]=E[b,a]=np.sign(slopes[a]*slopes[b])*Gamma[r,r].real/(2*np.pi)
    relative=E/np.sqrt(abs(slopes[:,None]*slopes[None,:]))
    return {'branch_pairs':branch_pairs,'Gamma':matrix_record(Gamma),
            'forward_E':matrix_record(E),
            'relative_forward_operator_norm':float(la.norm(relative,2)),
            'warning':'Forward quartics only; quadratic self-energy and higher connected terms separate.'}


def hf_diagnostic(U,T,M,F,fermi,extra_bond_quadratic=None):
    """First-order self-energy on the declared free Fermi sea."""
    n=len(T)
    D128=free_bond_density(T,M,F,fermi,128)
    D256=free_bond_density(T,M,F,fermi,256)
    quadrature_difference=float(la.norm(D128-D256,2))
    if quadrature_difference>1e-10:
        raise ArithmeticError(f'Free-sea quadrature has not converged: {quadrature_difference}')
    sigma=hartree_fock_bond(U,D256)
    delta=sigma.copy()
    if extra_bond_quadratic is not None:
        delta+=extra_bond_quadratic
    dT,dM,dF=bond_symbol(delta,n)
    shifts=[]
    for row in fermi['roots']:
        u=from_record(row['eigenvector'])
        shift=-np.vdot(u,evaluate_symbol(dT,dM,dF,row['k'])@u).real/row['slope']
        shifts.append(float(shift))
    ks=np.array([row['k'] for row in fermi['roots']])
    def signed_pair_gap(angles):
        return float(np.angle(np.exp(1j*(angles[0]+angles[-1]-angles[1]-angles[-2]))))
    out={'density_matrix':matrix_record(D256),
         'quadrature_128_256_operator_difference':quadrature_difference,
         'quadrature_panels':'Fermi roots plus +/-pi/2 and offsets +/-0.001,+/-0.01,+/-0.1 to resolve narrow avoided-crossing eigenvector rotation.',
         'HF_bond_quadratic':matrix_record(sigma),
         'linear_root_shifts':shifts,
         'largest_absolute_linear_root_shift':max(abs(np.asarray(shifts))),
         'opposite_pair_gap_03_minus_12_before':signed_pair_gap(ks),
         'opposite_pair_gap_03_minus_12_linear':signed_pair_gap(ks+np.asarray(shifts)),
         'status':'First-order Wick self-energy; no running/thermodynamic error bound.'}
    try:
        one_step=physical_fermi_data(T+dT,M+dM,F+dF)
        out['one_step_HF_quadratic_roots']=one_step
        out['opposite_pair_gap_03_minus_12_one_step']=signed_pair_gap(
            np.array([row['k'] for row in one_step['roots']]))
    except ValueError as error:
        out['one_step_HF_quadratic_root_failure']=str(error)
    return out
