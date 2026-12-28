#!/usr/bin/env python3
# Historical unrestricted-scope test: use the prior executable before mandatory 54/55 exclusion.
"""Full strict-catalogue CLI, sparse oracle, all 50 examples, 1/4 threads.
First regenerate the strict a header with --verify, and run C++ unit tests.
Usage: python tests/test_hnf53_optimization_cli.py /path/to/find-local-balance
"""
from collections import Counter
from pathlib import Path
import random, re, subprocess, sys, tempfile
from regression import format_line
from test_hnf52_cli import audit_catalog

def decode(k):
    c=tuple((k>>(6*q))&63 for q in range(7)); c=c+(32-sum(c),)
    a=tuple((k>>(42+6*z))&63 for z in range(3)); a=a+(32-sum(a),)
    assert min(c+a)>=0 and sum(i*n for i,n in enumerate(c))==sum(i*n for i,n in enumerate(a))
    return c,a

def hist4():
    for i in range(33):
        for j in range(33-i):
            for k in range(33-i-j): yield (i,j,k,32-i-j-k)

def fmt(pair, i):
    c,a=pair
    return format_line({q:n for q,n in enumerate(c) if n},{z:n for z,n in enumerate(a) if n},i)

def run(exe, folder, job, threads, data, strict=False):
    (folder/(job+'.in')).write_text(data,encoding='ascii')
    p=subprocess.run([exe,job,'--threads',str(threads),'--hnf-mode','all'],cwd=folder,check=True,
                     text=True,capture_output=True,timeout=240)
    if strict: assert 'General Hall solver calls: 0' in p.stdout,(job,p.stdout)
    return Counter((folder/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())

def check_geometry(root):
    # Explicit graph isomorphism: production index -> independent Cartesian index.
    amap=[0,2,1,8,6,24,3,9,14,4,28,22,17,27,16,30,26,25,7,5,31,15,10,12,18,11,19,20,29,23,13,21]
    cmap=[0,24,1,2,6,8,25,3,4,30,22,12,11,17,10,14,16,9,7,31,15,5,26,28,18,27,19,20,23,13,29,21]
    pts=[(x,y,z) for x in range(4) for y in range(4) for z in range(4) if (x+y+z)%2==0]
    lookup={p:i for i,p in enumerate(pts)}
    expected=[]
    for p in pts:
        row=set()
        for ax in range(3):
            for d in (-1,1):
                x=list(p);x[0]-=1;x[ax]+=d;row.add(lookup[tuple(v%4 for v in x)])
        expected.append(row)
    for mode in 'ac':
        text=(root/f'HNF/HNF_53_{mode}.cpp').read_text()
        block=text.split('static const int OCTAHEDRA[N_OCT][OCT_SIZE] = {')[1].split('};')[0]
        rows=[list(map(int,re.findall(r'\d+',a))) for a in re.findall(r'\{([^}]+)\}',block)]
        assert len(rows)==32 and all({cmap[j] for j in row}==expected[amap[i]] for i,row in enumerate(rows))
    text=(root/'HNF/HNF_53_a.cpp').read_text()
    partner=list(map(int,re.findall(r'\d+',text.split('static constexpr int MIXED_PARTNER[CF_SITES] = {')[1].split('};')[0])))
    assert len(partner)==32
    for mapping in (amap,cmap):
        for i,j in enumerate(partner):assert pts[mapping[j]]==tuple((v+2)%4 for v in pts[mapping[i]])
    print('HNF 53 graph relabeling and complementary-pair translation verified.')

def main():
    exe=str(Path(sys.argv[1]).resolve());root=Path(__file__).resolve().parents[1]
    audit_catalog(exe,root);check_geometry(root)
    header=(root/'HNF/HNF_53_a_strict_catalog.h').read_text()
    strict_a={decode(int(k,16)) for k in re.findall(r'0x([0-9A-F]+)ULL',header)}
    strict_c=set(); samples={'a':{},'c':{}}
    for line in (root/'tests/HNF_53_optimization_oracle.txt').read_text().splitlines():
        kind,*values=line.split();v=list(map(int,values))
        if kind=='strict':strict_c.add((tuple(v[4:]+[0]*4),tuple(v[:4])))
        else:
            pair=(tuple(v[1:9]),tuple(v[9:13]));d=v[0]
            assert pair not in samples[kind] or samples[kind][pair]==d
            samples[kind][pair]=d
    assert len(strict_a)==223701 and len(strict_c)==110
    # Include every strict positive plus 10,000 independently sampled
    # neutral negatives. No full-size input fixture is stored in the Library.
    rng=random.Random(53053);by_charge={}
    for a in hist4():by_charge.setdefault(sum(i*n for i,n in enumerate(a)),[]).append(a)
    negative=set()
    while len(negative)<10000:
        # Sample distinct histogram shapes, with a bias to low charges for neutrality.
        h=Counter(rng.choices(range(8),weights=[4,5,4,3,2,1,1,1],k=32))
        c=tuple(h[q] for q in range(8));Q=sum(i*n for i,n in enumerate(c))
        if Q>96:continue
        p=(c,rng.choice(by_charge[Q]))
        if p not in strict_a and p not in strict_c:negative.add(p)
    all_pairs=strict_a|strict_c|negative
    lines={p:fmt(p,i+1) for i,p in enumerate(sorted(all_pairs))};data='\n'.join(lines.values())+'\n'
    with tempfile.TemporaryDirectory(prefix='hnf53-cli-') as tmp:
        folder=Path(tmp)
        for m,ref in [('a',strict_a),('c',strict_c)]:
            expected=Counter(lines[p] for p in ref);job=f'local_balance_53_32_0_{m}'
            for t in (1,4):assert run(exe,folder,job,t,data,strict=True)==expected,(job,t)
            print(f'CELL 53 {m} D=0: {len(expected)}/{len(lines)} exact strict rows, 1/4 threads, zero Hall searches.')
        for m,s in samples.items():
            sample_lines={p:fmt(p,i+1) for i,p in enumerate(sorted(s))};data='\n'.join(sample_lines.values())+'\n'
            for d in (0,1,2,3,6,13,42,100000000):
                expected=Counter(l for p,l in sample_lines.items() if s[p]<=d);job=f'local_balance_53_32_{d}_{m}'
                for t in (1,4):assert run(exe,folder,job,t,data)==expected,(job,t)
                print(f'CELL 53 {m} D={d}: {len(expected)}/{len(s)} sparse oracle rows, 1/4 threads.')
        examples=0
        for p in sorted((root/'tests'/'fixtures'/'legacy_examples').glob('local_balance_*.in')):
            job=p.stem;ref=Counter((p.parent/('result_'+job[len('local_balance_'):]+'.txt')).read_text().splitlines())
            for t in (1,4):assert run(exe,folder,job,t,p.read_text())==ref,(job,t)
            examples+=1
        assert examples==50
        print(f'All {examples} unchanged project examples: exact output multisets, 1/4 threads.')
        for job in ['local_balance_53_32_0','local_balance_53_31_0_a','local_balance_53_32_-1_c']:
            (folder/(job+'.in')).write_text('B32+2 | Y32-2 ch=64 1\n')
            r=subprocess.run([exe,job,'--threads','1','--hnf-mode','all'],cwd=folder,capture_output=True,timeout=10)
            assert r.returncode==2,job
        print('Invalid job arguments rejected. PASS.')
if __name__=='__main__':main()
