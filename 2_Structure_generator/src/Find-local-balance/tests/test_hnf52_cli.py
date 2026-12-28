#!/usr/bin/env python3
"""CLI integration tests and complete CF32 registry audit.
Usage: python tests/test_hnf52_cli.py /path/to/find-local-balance
The C++ test checks all neutral histograms; this test checks all strict
positives plus a deterministic broad neutral sample and arbitrary-D cases.
"""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import random, re, subprocess, sys, tempfile
from regression import format_line

def reference(path):
    strict=[set(),set()]; samples=[{},{}]
    for line in path.read_text().splitlines():
        kind,m,q,a,*tail=line.split(); m=int(m)
        pair=(tuple(map(int,q)),tuple(map(int,a)))
        if kind=='strict': strict[m].add(pair)
        else: samples[m][pair]=int(tail[0])
    assert tuple(map(len,strict))==(219,8)
    assert tuple(map(len,samples))==(80,80)
    assert samples[0].keys()==samples[1].keys()
    return strict,samples

def audit_catalog(exe,root):
    catalog=next((p for p in (root/'CF32_parents.txt',root.parent/'CF32_parents.txt') if p.is_file()),None)
    if catalog is None: raise FileNotFoundError('CF32_parents.txt required in project or parent folder for catalog audit')
    cells={int(c):(int(n),tuple(map(int,re.findall(r'\d+',h)))) for c,n,h in re.findall(r'(?m)^CELL (\d+)\s*\n\s*index_cation_sites: (\d+)\s*\n\s*representative_row_HNF: (\[[^\]]+\])',catalog.read_text())}
    assert len(cells)==25
    expected={f'CELL {c}, N={n}, center={m}' for c,(n,_) in cells.items() for m in 'ac'}
    registered=subprocess.check_output([exe,'--list'],text=True).splitlines()
    assert len(registered)==50 and set(registered)==expected
    sources=set(re.findall(r'HNF[\\/]HNF_(\d+)_([ac])\.cpp',(root.parent/'build_find_local_balance.rsp').read_text()))
    assert sources=={(str(c),m) for c in cells for m in 'ac'}
    for c,(n,h) in cells.items():
        for m in 'ac':
            text=(root/f'HNF/HNF_{c}_{m}.cpp').read_text()
            desc=re.search(r'const SolverDescriptor\s+HNF_'+str(c)+'_'+m+r'\s*\{\s*(\d+)\s*,\s*(\w+)\s*,\s*(\{\{\{.*?\}\}\})',text,re.S)
            assert desc and int(desc[1])==c and tuple(map(int,re.findall(r'\d+',desc[3])))==h,(c,m)
            assert h[0]*h[4]*h[8]==n
    print('CF32 catalog audit: 25 cells, 50 registered directions, all descriptor HNFs and build sources match.')

def run(exe, folder, job, threads, data):
    p=folder/(job+'.in'); p.write_text(data,encoding='ascii')
    subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=folder,check=True,
                   stdout=subprocess.DEVNULL,timeout=240)
    return Counter((folder/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())

def lines_for(pairs):
    return {p:format_line(Counter(p[0]),Counter(p[1]),i+1) for i,p in enumerate(sorted(pairs))}

def main():
    exe=str(Path(sys.argv[1]).resolve()); root=Path(__file__).resolve().parents[1]
    strict,samples=reference(root/'tests/HNF_52_oracle.txt')
    audit_catalog(exe,root)
    # Broad deterministic sampling of histograms, rather than raw permutations.
    rng=random.Random(5202026)
    by_total={}
    for a in combinations_with_replacement(range(4),20):by_total.setdefault(sum(a),[]).append(a)
    neutral=set(strict[0])|set(strict[1])
    neutral.update(p for p in samples[0] if sum(p[0])==sum(p[1]))
    for _ in range(100000):
        q=tuple(sorted(rng.choices(range(8),k=20)))
        if sum(q) in by_total: neutral.add((q,rng.choice(by_total[sum(q)])))
        if len(neutral)>=10000: break
    assert len(neutral)==10000
    all_lines=lines_for(neutral); sample_lines=lines_for(samples[0])
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        for m,mode in enumerate('ac'):
            data='\n'.join(all_lines.values())+'\n'
            expected=Counter(all_lines[p] for p in strict[m]); job=f'local_balance_52_20_0_{mode}'
            for t in (1,4): assert run(exe,folder,job,t,data)==expected,(job,t)
            print(f'CELL 52 {mode} D=0: {len(expected)}/{len(neutral)}, exact oracle set, 1/4 threads')
            data='\n'.join(sample_lines.values())+'\n'
            for d in (0,1,2,3,13,42,100000000):
                expected=Counter(line for p,line in sample_lines.items() if samples[m][p]<=d)
                job=f'local_balance_52_20_{d}_{mode}'
                for t in (1,4):assert run(exe,folder,job,t,data)==expected,(job,t)
                print(f'CELL 52 {mode} D={d}: {len(expected)}/80 sample, exact oracle set, 1/4 threads')
        for p in sorted((root/'tests'/'fixtures'/'legacy_examples').glob('local_balance_*.in')):
            job=p.stem;data=p.read_text();ref=Counter((p.parent/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())
            for t in (1,4):assert run(exe,folder,job,t,data)==ref,(job,t)
            print(f'Example {job}: exact match 1/4 threads')
        for job in ['local_balance_52_20_0','local_balance_52_19_0_a','local_balance_52_20_-1_c']:
            (folder/(job+'.in')).write_text('B20+2 | Y20-2 ch=40 1\n')
            r=subprocess.run([exe,job,'--threads','1','--hnf-mode','all'],cwd=folder,capture_output=True,timeout=10)
            assert r.returncode==2,job
        print('Missing direction, wrong N and negative D rejected.')
if __name__=='__main__':main()
