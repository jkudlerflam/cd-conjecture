"""Check transported against separately computed modes and spectral weights."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import numpy as np
from power_test import read
from real_test import test_data
from ring_real import run, conjugate, partner

HERE=Path(__file__).resolve().parent


def grouped(rows):
    gap,A=zip(*rows)
    A=np.array(A)
    cuts=np.r_[0,np.nonzero(np.diff(gap)>1.e-8)[0]+1,len(gap)]
    return np.array(gap),np.array([A[a:b].T@A[a:b] for a,b in zip(cuts,cuts[1:])])


def check(L,powers=True):
    kinds=set()
    count=0
    def dispatch(fn,tasks):
        nonlocal count
        for args in tasks:
            result=fn(args)
            if args[4]:
                count+=1
                assert conjugate(conjugate(result))==result
            yield result
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        total=0
        for h in (1772,1783):
            with redirect_stdout(StringIO()):
                run(L,h/1000,20,folder,dispatch,powers,paired=True)
            ref,levels=read(HERE/"powers",L,h,check=False)
            total+=len(ref)
            for p,m,n in ref:
                kinds.add("fixed" if m==partner(L,p,m) else "exchanged")
            if not powers:
                continue
            got,groups=read(folder,L,h,check=False)
            assert got.keys()==groups.keys()==ref.keys()==levels.keys()
            for key,values in ref.items():
                assert set(got[key])==set(values)==set(range(5))
                for r,M in values.items():
                    np.testing.assert_allclose(got[key][r],M,rtol=1.e-7,atol=1.e-7)
                for x,y in zip(grouped(groups[key]),grouped(levels[key])):
                    np.testing.assert_allclose(x,y,rtol=1.e-7,atol=1.e-7)
        with redirect_stdout(StringIO()):
            test_data(folder,L)
        assert 2*count==total
        print(L,"solved",count,"of",total,"channels, powers",powers,*sorted(kinds))
    return kinds


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--through",type=int,default=14)
    args=parser.parse_args()
    found=set()
    for L in range(8,args.through+1,2):
        found.update(check(L))
    assert found=={"fixed","exchanged"}
    check(10,False)
