#!/usr/bin/env python3
"""CLI integration tests for CELL 25; Python stdlib only.
Usage: python tests/test_hnf25_cli.py /path/to/find-local-balance
Expected counts are from independent exhaustive tests/test_hnf25.cpp.
"""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess, sys, tempfile
from regression import format_line

def run(exe, folder, job, threads, data):
    p=folder/(job+'.in'); p.write_text(data,encoding='ascii')
    subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=folder,check=True,
                   stdout=subprocess.DEVNULL,timeout=120)
    return Counter((folder/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())

def main():
    exe=str(Path(sys.argv[1]).resolve())
    examples=Path(__file__).resolve().parents[1]/'tests'/'fixtures'/'legacy_examples'
    qh=list(combinations_with_replacement(range(8),7))
    ah=list(combinations_with_replacement(range(4),7))
    lines=[format_line(Counter(q),Counter(a),i*len(ah)+j+1)
           for i,q in enumerate(qh) for j,a in enumerate(ah) if sum(q)==sum(a)]
    assert len(lines)==5669
    data='\n'.join(lines)+'\n'
    expected={'a':{0:11,1:211,2:1459,3:2962,13:5668,42:5669},
              'c':{0:4,1:19,2:112,3:232,13:2260,42:5669}}
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        for mode, values in expected.items():
            for d,count in values.items():
                job=f'local_balance_25_7_{d}_{mode}'
                a=run(exe,folder,job,1,data);b=run(exe,folder,job,4,data)
                assert a==b and sum(a.values())==count and not (a-Counter(lines)), (mode,d)
                print(f'CELL 25 {mode} D={d}: {count}/5669; 1/4 threads exact match')
        for p in sorted(examples.glob('local_balance_*.in')):
            job=p.stem; data=p.read_text()
            reference=Counter((examples/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())
            for t in (1,4): assert run(exe,folder,job,t,data)==reference,(job,t)
            print(f'Example {job}: exact match 1/4 threads')
        for job in ['local_balance_25_7_0','local_balance_25_6_0_a','local_balance_25_7_-1_c']:
            (folder/(job+'.in')).write_text('A7+2 | Y7-2 ch=14 1\n')
            r=subprocess.run([exe,job,'--threads','1','--hnf-mode','all'],cwd=folder,capture_output=True,timeout=10)
            assert r.returncode==2,job
        print('Missing direction, wrong N and negative D rejected.')
if __name__=='__main__':main()
