#!/usr/bin/env python3
"""Independent exhaustive HNF 14 oracle (Python + NumPy).
Usage: python tests/test_hnf14.py /path/to/find-local-balance
All 8^5 * 4^5 site assignments, including nonneutral ones. Geometry from
Cartesian nearest neighbors, not the cycle or algebraic solver formulas.
"""
from collections import Counter
from itertools import product, combinations_with_replacement
from pathlib import Path
import subprocess, sys, tempfile
import numpy as np
from regression import format_line
N=5

def neighbors():
    H=((1,0,0),(0,1,1),(0,0,5))
    def reduce(v):
        x,y,z=v
        assert (x+y+z)%2==0
        r=[(y+z-x)//2,(x+z-y)//2,(x+y-z)//2]
        for i in range(3):
            k=r[i]//H[i][i]
            for j in range(i,3): r[j]-=k*H[i][j]
        assert r[0]==r[1]==0
        return r[2]
    octs=[]
    for i in range(N):
        a=(i-1,i,0)
        octs.append([reduce(tuple(a[j]+(sign if j==axis else 0) for j in range(3)))
                     for axis in range(3) for sign in (-1,1)])
    assert all(len(o)==6 and sorted(Counter(o).values())==[2,2,2] for o in octs)
    assert Counter(j for o in octs for j in o)=={i:6 for i in range(N)}
    print('Independent Cartesian neighbor lists:',octs,flush=True)
    return octs

def oracle():
    octs=neighbors()
    cq=list(combinations_with_replacement(range(8),N)); ca=list(combinations_with_replacement(range(4),N))
    ci={q:i for i,q in enumerate(cq)}; ai={a:i for i,a in enumerate(ca)}
    q_assign=list(product(range(8),repeat=N)); a_assign=list(product(range(4),repeat=N))
    q=np.array(q_assign,dtype=np.int16); a=np.array(a_assign,dtype=np.int16)
    qi=np.array([ci[tuple(sorted(v))] for v in q_assign]); aj=np.array([ai[tuple(sorted(v))] for v in a_assign])
    sums=q[:,np.array(octs)].sum(axis=2,dtype=np.int16)
    best=np.full((len(cq),len(ca)),100,dtype=np.int16)
    for start in range(0,len(q),128):
        s=sums[start:start+128]
        errors=np.abs(s[:,None,:]-6*a[None,:,:])
        errors=np.where(a[None,:,:]!=0,errors,0)
        d=errors.max(axis=2)
        np.minimum.at(best,(qi[start:start+len(s),None],aj[None,:]),d)
    assert np.all(best<=36)
    cases=[]
    for i,qh in enumerate(cq):
        for j,ah in enumerate(ca):
            cases.append((format_line(Counter(qh),Counter(ah),len(cases)+1),int(best[i,j]),sum(qh)==sum(ah)))
    assert len(cases)==44352
    print(f'Oracle: {8**5*4**5:,} assignments; {len(cases):,} histogram pairs; '
          f'{sum(n for _,_,n in cases)} neutral; max threshold={best.max()}',flush=True)
    return cases

def main():
    if len(sys.argv)!=2: raise SystemExit(__doc__)
    exe=str(Path(sys.argv[1]).resolve()); cases=oracle()
    data='\n'.join(line for line,_,_ in cases)+'\n'
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)
        for d,threads in [(d,1) for d in range(37)]+[(0,4),(1,4),(2,4),(3,4),(36,4),(100000000,4)]:
            job=f'local_balance_14_5_{d}_a'
            result=f'result_14_5_{d}_a.txt'
            (p/(job+'.in')).write_text(data)
            subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=p,stdout=subprocess.DEVNULL,check=True,timeout=120)
            actual=Counter((p/result).read_text().splitlines())
            expect=Counter(line for line,threshold,_ in cases if threshold<=d)
            assert actual==expect,(d,threads,list((expect-actual).items())[:3],list((actual-expect).items())[:3])
            neutral=sum(n for _,threshold,n in cases if threshold<=d)
            print(f'D={d}, threads={threads}: {sum(actual.values())} accepted ({neutral} neutral), exact match',flush=True)
    print(f'All HNF 14 exhaustive tests passed: {len(cases)*43:,} line checks.',flush=True)
if __name__=='__main__': main()
