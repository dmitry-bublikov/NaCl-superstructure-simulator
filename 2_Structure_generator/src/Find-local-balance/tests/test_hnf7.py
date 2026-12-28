#!/usr/bin/env python3
"""Exhaustive independent HNF 7 oracle, Python stdlib only.
Usage: python tests/test_hnf7.py /path/to/find-local-balance
Constructs neighbors from doubled Cartesian coordinates and the row HNF,
then enumerates ALL 8^4 * 4^4 site assignments (including nonneutral ones).
No opposite-pair reduction or greedy matching is used in the oracle.
"""
from collections import Counter
from itertools import product, combinations_with_replacement
from pathlib import Path
import subprocess
import sys
import tempfile
from regression import format_line


def neighbors():
    # Cation reps n=(0,0,j) in primitive fcc basis. Doubled Cartesian
    # coordinates (j,j,0). Anions shifted by (-1,0,0). Axial nearest
    # neighbors are one doubled Cartesian unit away.
    reps = [(j,j,0) for j in range(4)]
    def primitive(v):
        x,y,z = v
        assert (x+y+z)%2 == 0
        return ((y+z-x)//2,(x+z-y)//2,(x+y-z)//2)
    def reduce(v):
        # For row HNF diag(1,1,4), only third residue remains.
        return primitive(v)[2] % 4
    octs=[]
    for x,y,z in reps:
        a=(x-1,y,z)
        octs.append([reduce(tuple(a[i]+(s if i==axis else 0)
                                  for i in range(3)))
                     for axis in range(3) for s in (-1,1)])
    assert all(len(o)==6 and sorted(Counter(o).values())==[3,3] for o in octs)
    assert Counter(j for o in octs for j in o)=={j:6 for j in range(4)}
    print('Independent Cartesian neighbor lists:',octs,flush=True)
    return octs


def main():
    if len(sys.argv)!=2: raise SystemExit(__doc__)
    exe=str(Path(sys.argv[1]).resolve())
    octs=neighbors()
    # Minimum possible D for each pair of sorted charge multisets.
    # All anion assignments include zero charge (vacancy, no equation).
    a_assign=[(tuple(sorted(a)),tuple((i,6*z) for i,z in enumerate(a) if z))
              for a in product(range(4),repeat=4)]
    best={}
    for q in product(range(8),repeat=4):
        cq=tuple(sorted(q))
        sums=[sum(q[j] for j in o) for o in octs]
        for ca,occupied in a_assign:
            d=max((abs(sums[i]-target) for i,target in occupied),default=0)
            key=(cq,ca)
            if d<best.get(key,100): best[key]=d
    cases=[]
    for q in combinations_with_replacement(range(8),4):
        for a in combinations_with_replacement(range(4),4):
            cases.append((format_line(Counter(q),Counter(a),len(cases)+1),best[q,a],sum(q)==sum(a)))
    assert len(cases)==len(best)==11550
    print('Oracle: 1,048,576 assignments; 11,550 histogram pairs; '
          f'{sum(neutral for _,_,neutral in cases)} neutral; max threshold={max(best.values())}',flush=True)
    # 36 is the largest possible absolute error (42-6); D>36 cannot
    # change acceptance. Also test max supported D and parallel repeats.
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)
        for d,threads in [(d,1) for d in range(37)]+[(0,4),(1,4),(2,4),(3,4),(36,4),(100000000,4)]:
            job=f'local_balance_7_4_{d}_a'
            result=f'result_7_4_{d}_a.txt'
            (p/(job+'.in')).write_text('\n'.join(line for line,_,_ in cases)+'\n')
            subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=p,stdout=subprocess.DEVNULL,check=True,timeout=120)
            actual=Counter((p/result).read_text().splitlines())
            expect=Counter(line for line,threshold,_ in cases if threshold<=d)
            assert actual==expect, (d,threads,list((expect-actual).items())[:3],list((actual-expect).items())[:3])
            neutral=sum(neutral for _,threshold,neutral in cases if threshold<=d)
            print(f'D={d}, threads={threads}: {sum(actual.values())} accepted ({neutral} neutral), exact match',flush=True)
    print('All HNF 7 exhaustive tests passed.',flush=True)

if __name__=='__main__': main()
