#!/usr/bin/env python3
"""CLI integration tests for CELL 47, reference from independent test_hnf47.cpp.
Usage: python tests/test_hnf47_cli.py /path/to/find-local-balance
"""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess, sys, tempfile
from regression import format_line

def reference(path):
    strict=[set(),set()]; samples=[{},{}]
    for line in path.read_text().splitlines():
        kind,m,q,a,*tail=line.split(); m=int(m)
        pair=(tuple(map(int,q)),tuple(map(int,a)))
        if kind=='strict': strict[m].add(pair)
        else: samples[m][pair]=int(tail[0])
    assert tuple(map(len,strict))==(194,8)
    assert tuple(map(len,samples))==(85,85)
    assert samples[0].keys()==samples[1].keys()
    return strict,samples

def run(exe, folder, job, threads, data):
    p=folder/(job+'.in'); p.write_text(data,encoding='ascii')
    subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=folder,check=True,
                   stdout=subprocess.DEVNULL,timeout=120)
    return Counter((folder/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())

def lines_for(pairs):
    return {p:format_line(Counter(p[0]),Counter(p[1]),i+1) for i,p in enumerate(pairs)}

def main():
    exe=str(Path(sys.argv[1]).resolve()); root=Path(__file__).resolve().parents[1]
    strict,samples=reference(root/'tests/HNF_47_oracle.txt')
    registered=subprocess.check_output([exe,'--list'],text=True).splitlines()
    assert registered.count('CELL 47, N=13, center=a')==1
    assert registered.count('CELL 47, N=13, center=c')==1
    assert len(registered)==len(set(registered))==50
    by_total={}
    for a in combinations_with_replacement(range(4),13):by_total.setdefault(sum(a),[]).append(a)
    neutral=[(q,a) for q in combinations_with_replacement(range(8),13) for a in by_total.get(sum(q),[])]
    assert len(neutral)==253989
    all_lines=lines_for(neutral); sample_lines=lines_for(sorted(samples[0]))
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        for m,mode in enumerate('ac'):
            data='\n'.join(all_lines.values())+'\n'
            expected=Counter(all_lines[p] for p in strict[m]); job=f'local_balance_47_13_0_{mode}'
            for t in (1,4): assert run(exe,folder,job,t,data)==expected,(job,t)
            print(f'CELL 47 {mode} D=0: {len(expected)}/253989, exact oracle set, 1/4 threads')
            data='\n'.join(sample_lines.values())+'\n'
            for d in (0,1,2,3,13,42,100000000):
                expected=Counter(line for p,line in sample_lines.items() if samples[m][p]<=d)
                job=f'local_balance_47_13_{d}_{mode}'
                for t in (1,4):assert run(exe,folder,job,t,data)==expected,(job,t)
                print(f'CELL 47 {mode} D={d}: {len(expected)}/85 sample, exact oracle set, 1/4 threads')
        for p in sorted((root/'tests'/'fixtures'/'legacy_examples').glob('local_balance_*.in')):
            job=p.stem;data=p.read_text();ref=Counter((p.parent/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())
            for t in (1,4):assert run(exe,folder,job,t,data)==ref,(job,t)
            print(f'Example {job}: exact match 1/4 threads')
        for job in ['local_balance_47_13_0','local_balance_47_12_0_a','local_balance_47_13_-1_c']:
            (folder/(job+'.in')).write_text('B13+2 | Y13-2 ch=26 1\n')
            r=subprocess.run([exe,job,'--threads','1','--hnf-mode','all'],cwd=folder,capture_output=True,timeout=10)
            assert r.returncode==2,job
        print('Missing direction, wrong N and negative D rejected.')
if __name__=='__main__':main()
