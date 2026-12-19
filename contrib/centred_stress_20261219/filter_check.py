"""Test the two positive stress filters on the critical and frustrated spin rings."""
import numpy as np
from qubit import XX,bond,cells,decompose


def etas(L,q):
    e=np.sqrt(q)+(L*q)**(-.125)
    return np.array([e,e+(L*q**3)**(-.5)])


def weight(gap,width):
    return (gap/(gap**2+width**2))**2


def spin(L,h):
    raw=bond(h)
    a,b=decompose(raw)
    J=2*np.linalg.norm(a,2)+4*np.linalg.norm(b,2)
    c=cells(L,raw)
    E,U=np.linalg.eigh(c.sum(axis=0))
    base=np.flatnonzero(E<E[0]+1.e-10)
    gaps=E-E[0]
    gaps[base]=0.
    peak=0.
    for m in range(1,L//2+1):
        q=2*np.pi*m/L
        F=np.tensordot(np.exp(1j*q*np.arange(L)),c,axes=1)
        W=weight(gaps[:,None],J*q*etas(L,q))
        mat=U.T.conj()@F@U[:,base]
        val=np.array([np.linalg.eigvalsh(mat.conj().T@(w[:,None]*mat)/L)[-1]
                      for w in W.T])
        peak=max(peak,val[1]/q)
        assert peak<=(4+2*np.pi)/(16*np.pi)+.25+1.e-10
        if h==XX:
            y=(np.arange(m)+.5-m/2+(L%2)/4)*2*np.pi/L
            gap=4*np.sin(q/2)*np.cos(y)
            ref=(2*np.sin(y)*np.cos(q/2))**2@weight(gap[:,None],J*q*etas(L,q))/L
            np.testing.assert_allclose(val,ref,rtol=0.,atol=1.e-11)
        if h==(1.,0.,0.,0.,-.5) and L%2:
            r=np.hypot(.5-np.cos(q),np.sin(q))
            amp=(r+.5)**2*(1+(np.cos(q)-.5)/r)/2
            single=amp*weight(2*r-1,J*q*etas(L,q))/L
            assert np.min(val-single)>-1.e-10
    print(L,h,"ground rank",len(base),"max R1/q %.9g"%peak)


def large(L,m):
    q=2*np.pi*m/(L-1)
    t=q/2
    # XX, J=4. Bound each squared attenuation by its endpoint values.
    eta=etas(L-1,q)
    y=(2*eta*t/np.sin(t))**2
    lo=(1.-1./m**2)*(t/np.tan(t))**2/(1+y/np.cos(t)**2)**2
    hi=(1.-1./m**2)/(1+y)**2
    # Odd Ising, J=5, g=1/2. Evaluate only the forced scattering.
    q=2*np.pi*m/L
    eta=etas(L,q)
    t=q/2
    r=np.hypot(.5-np.cos(q),np.sin(q))
    gap=4*np.sin(t)**2/(r+.5)
    amp=(r+.5)**2*(1+(np.cos(q)-.5)/r)/2
    raw=12*amp/m/gap**2
    new=12*amp*weight(gap,5*q*eta)/m
    print("L",L,"m",m,"XX 12L R/m intervals")
    for j in (0,1):
        print(j,"%.10g %.10g"%(lo[j],hi[j]),"Ising raw %.7g filtered %.7g"%(raw,new[j]))


if __name__=="__main__":
    for L in (5,6,7,8):
        for h in [XX,(1.,0.,0.,0.,-.5),(-1.,0.,0.,0.,1.),(0.,0.,1.,0.,0.)]:
            spin(L,h)
    for k in (1,2,3,4):
        large(10**(10*k)+1,10**(7*k))
