"""Independent relative input errors with mixed probes. Outer relaxation."""
from itertools import product
from mix import matrix, load, np, linprog, Path, sys, frozen, describe


def intervals(x,eps,lo,hi):
    n=len(x)
    for s in product((-1,1),repeat=4):
        sig=np.array([1,*s])
        a=np.vstack((x,-x))*sig-eps*np.vstack((abs(x),abs(x)))
        b=np.repeat([1+eps,eps-1],n)
        if hi<np.inf:
            a=np.vstack((a, np.array([[-hi,1,0,0,1],[lo,-1,0,0,-1]])*sig))
            b=np.r_[b,0,0]
        v=np.array([1.,0,0,0,0])
        left=linprog(v,A_ub=a,b_ub=b,method="highs")
        if left.status==2:
            continue
        assert left.success,left.message
        right=linprog(-v,A_ub=a,b_ub=b,method="highs")
        assert right.status in (0,3),right.message
        yield left.fun,np.inf if right.status==3 else -right.fun,s


def match(x,eps,lo,hi):
    blocks=[x.reshape(-1,2,108,9)[:,i,:,:].reshape(-1,9)[:,[0,*range(j,j+4)]]
            for i,j in enumerate((1,5))]
    left=list(intervals(blocks[0],eps,lo,hi))
    if not left:
        return None
    for r0,r1,s in intervals(blocks[1],eps,lo,hi):
        for l0,l1,t in left:
            if max(l0,r0)<=min(l1,r1) and min(l1,r1)>0:
                return max(l0,r0),min(l1,r1),t,s


if __name__=="__main__":
    xs=[]
    for f in sys.argv[1:]:
        x=matrix(load(Path(f)))
        xs.append(x)
        print("condition",np.linalg.cond(x))
        describe(x,frozen(x))
        describe(x,frozen(x,[(0,4)]*2))
        for eps in (.02,.05):
            print("trace [0,4] eps",eps,"first match",match(x,eps,0,4))
    for name,x in zip(("128E","256E","256O","128E+256E"),xs+[np.vstack(xs[:2])]):
        d=x.reshape(-1,216,9)[:,:108,:5].reshape(-1,5)
        for eps in (.05,.06,.07):
            print(name,"eps",eps,"tr [.94,2.57] signs",list(intervals(d,eps,.94,2.57)))
