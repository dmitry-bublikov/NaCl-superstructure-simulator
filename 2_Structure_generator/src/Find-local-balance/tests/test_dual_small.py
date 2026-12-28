#!/usr/bin/env python3
"""Full-assignment independent oracle for HNF 7 and 14, both directions.
NumPy required. Usage: python tests/test_dual_small.py /path/to/executable
Checks minimum feasible D for every histogram using all site assignments.
"""
from collections import Counter
from itertools import product, combinations_with_replacement
from pathlib import Path
import subprocess, sys, tempfile
import numpy as np
from regression import format_line
from test_hnf7 import neighbors as geom7
from test_hnf14 import neighbors as geom14

def oracle(n, octs, direction):
    if direction=='c':
        octs=[[i for i,o in enumerate(octs) for k in o if k==j] for j in range(n)]
    assert all(len(o)==6 for o in octs)
    qh=list(combinations_with_replacement(range(8),n)); ah=list(combinations_with_replacement(range(4),n))
    nh,ch=(qh,ah) if direction=='a' else (ah,qh)
    nh_i={v:i for i,v in enumerate(nh)}; ch_i={v:i for i,v in enumerate(ch)}
    na=list(product(range(8 if direction=='a' else 4),repeat=n)); ca=list(product(range(4 if direction=='a' else 8),repeat=n))
    neighbors=np.array(na,dtype=np.int16); centers=np.array(ca,dtype=np.int16)
    ni=np.array([nh_i[tuple(sorted(v))] for v in na]); ci=np.array([ch_i[tuple(sorted(v))] for v in ca])
    sums=neighbors[:,np.array(octs)].sum(axis=2,dtype=np.int16)
    best=np.full((len(nh),len(ch)),100,dtype=np.int16)
    for i in range(0,len(sums),128):
        ss=sums[i:i+128]
        for j in range(0,len(centers),2048):
            cc=centers[j:j+2048]
            e=np.where(cc[None,:,:]!=0,np.abs(ss[:,None,:]-6*cc[None,:,:]),0).max(axis=2)
            np.minimum.at(best,(ni[i:i+len(ss),None],ci[None,j:j+len(cc)]),e)
    if direction=='c': best=best.T
    assert best.max()<=42
    return [(format_line(Counter(q),Counter(a),i*len(ah)+j+1),int(best[i,j]),sum(q)==sum(a)) for i,q in enumerate(qh) for j,a in enumerate(ah)]

def check(exe,cell,n,octs,direction):
    cases=oracle(n,octs,direction); maxd=max(t for _,t,_ in cases)
    data='\n'.join(line for line,_,_ in cases)+'\n'
    # Full histogram comparison for D=0 and all distinct positive thresholds.
    runs=[(d,1) for d in sorted({t for _,t,_ in cases}|{0,1,2,3})]+[(0,4),(3,4),(100000000,4)]
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)
        for d,threads in runs:
            job=f'local_balance_{cell}_{n}_{d}_{direction}'
            (p/(job+'.in')).write_text(data)
            subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=p,stdout=subprocess.DEVNULL,check=True,timeout=120)
            actual=Counter((p/f'result_{cell}_{n}_{d}_{direction}.txt').read_text().splitlines())
            expect=Counter(line for line,threshold,_ in cases if threshold<=d)
            assert actual==expect,(cell,direction,d,threads,list((expect-actual).items())[:3],list((actual-expect).items())[:3])
            if d==0 and threads==1:
                print(f'CELL {cell} {direction}: D=0: {len(actual)} accepted, {sum(neutral for _,threshold,neutral in cases if threshold==0)} neutral',flush=True)
    print(f'CELL {cell} {direction}: {8**n*4**n:,} assignments, {len(cases):,} histograms, {len(cases)*len(runs):,} line checks, max D={maxd}, exact match',flush=True)

if __name__=='__main__':
    if len(sys.argv)!=2: raise SystemExit(__doc__)
    exe=str(Path(sys.argv[1]).resolve())
    for cell,n,geom in [(7,4,geom7),(14,5,geom14)]:
        octs=geom()
        for direction in ('a','c'): check(exe,cell,n,octs,direction)
