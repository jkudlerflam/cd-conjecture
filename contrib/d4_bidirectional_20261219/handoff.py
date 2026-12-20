"""The two wall shifts in the original (unrotated data) reader basis."""
from dimer import k, np, at, D, head, I, X, Z, H

Y = 1j*X@Z
omega = np.exp(1j*np.pi*np.array([1, -1])/4)/np.sqrt(2.)
wall = k(H,I)@head@omega
m = k(I[:,0],H[:,0])[:,None]
n = (m+1j*k(I[:,1],H[:,1])[:,None])/np.sqrt(2.)


def check():
    assert np.linalg.norm((np.eye(4)+k(X,X))@wall) < 1e-13
    assert np.linalg.norm((np.eye(4)+k(Z,Y))@wall) < 1e-13
    assert np.linalg.norm(2*wall[0]-1) < 1e-13
    G = sum(at(D,i,5) for i in range(4))
    # A Y dimer. Left endpoint label and incoming X data to free X and pinned wall.
    T = k(I,m,head@omega[:,None]).conj().T@np.linalg.solve(G,k(head,n,I))
    ref = k(I,I[0:1])
    assert np.linalg.norm(T-2*np.sqrt(2)*ref/11) < 1e-13
    # An X dimer. Pinned wall and Y data to free Y and new right-path label.
    T = k(H,n,head).conj().T@np.linalg.solve(G,k(head@omega[:,None],m,H))
    ref = 1j*k(I[:,1:2], X)
    assert np.linalg.norm(T-2*np.sqrt(2)*ref/11) < 1e-13
    print("Both complete path shift blocks passed")


if __name__ == "__main__":
    check()
