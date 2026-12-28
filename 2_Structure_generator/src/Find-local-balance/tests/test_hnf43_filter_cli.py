#!/usr/bin/env python3
"""Independent cyclic-site oracle and CLI regression for CELL 43.
Usage: python tests/test_hnf43_filter_cli.py /path/to/find-local-balance [baseline]
Only Python standard library is needed. Tests labelled species, both centres,
D=0 and nonzero D, vacancies, modes, thread safety and legacy output names.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path
import subprocess, sys, tempfile

N=12
FULL=(1<<N)-1
OFFSETS=(0,2,3,4,5,7)
PERIOD_ID={1:1,2:2,3:5,4:9,6:20,12:43}

@lru_cache(None)
def layouts(k):
    out=[]
    for sites in combinations(range(N),k):
        mask=sum(1<<i for i in sites)
        period=next(p for p in PERIOD_ID if all(((mask>>i)&1)==((mask>>((i+p)%N))&1) for i in range(N)))
        out.append((mask,period))
    return out

@lru_cache(None)
def neighbor_rows(k,direction):
    offsets=OFFSETS if direction=='a' else tuple(-d for d in OFFSETS)
    return [(mask,period,tuple(sum((mask>>((r+d)%N))&1 for d in offsets) for r in range(N))) for mask,period in layouts(k)]

# One or two labelled components per side, even if their charges coincide.
def oracle(c,a,D,direction,excluded):
    neigh,cent=(c,a) if direction=='a' else (a,c)
    nz=neigh[0][1]; dz=(neigh[1][1]-nz) if len(neigh)==2 else 0
    k=neigh[1][0] if len(neigh)==2 else 0
    ck=cent[1][0] if len(cent)==2 else 0
    for _,p,counts in neighbor_rows(k,direction):
        sums=[6*nz+dz*v for v in counts]
        low=cent[0][1]
        allowed_low=sum(1<<r for r,s in enumerate(sums) if low==0 or abs(s-6*low)<=D)
        if len(cent)==1:
            if allowed_low==FULL and PERIOD_ID[p] not in excluded: return True
            continue
        high=cent[1][1]
        allowed_high=sum(1<<r for r,s in enumerate(sums) if high==0 or abs(s-6*high)<=D)
        if (allowed_low|allowed_high)!=FULL: continue
        mandatory=FULL^allowed_low
        if mandatory.bit_count()>ck or allowed_high.bit_count()<ck: continue
        for m,q in layouts(ck):
            if (m&~allowed_high)==0 and (m&mandatory)==mandatory and PERIOD_ID[lcm(p,q)] not in excluded: return True
    return False

def line(c,a,tag):
    def side(x,letters,sign):
        return ' '.join((f'V{k} 0' if z==0 else f'{letters[i]}{k}{sign}{z}') for i,(k,z) in enumerate(x))
    return f'{side(c,"AB","+")} | {side(a,"XY","-")} ch={sum(k*z for k,z in c)} {tag}'

def run(exe,folder,direction,D,rows,args,suffix,threads=2):
    job=f'local_balance_43_12_{D}_{direction}'
    (folder/(job+'.in')).write_text('\n'.join(rows)+'\n',encoding='ascii')
    p=subprocess.run([str(exe),job+'.in','--threads',str(threads),*args],cwd=folder,check=True,capture_output=True,text=True,timeout=120)
    return Counter((folder/f'result_43_12_{D}_{direction}{suffix}.txt').read_text().splitlines())

def main():
    exe=Path(sys.argv[1]).resolve(); baseline=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else None
    # Exhaust every neutral histogram with coefficients multiples of 6,
    # including two distinct equal-charge species. The arithmetic shortcut
    # cannot skip these cases in assigned mode.
    def comps(limit):
        yield from [((12,z),) for z in range(limit+1)]
        yield from [((6,z),(6,w)) for z,w in combinations_with_replacement(range(limit+1),2) if z or w]
    pairs=[(c,a) for c in comps(7) for a in comps(3) if sum(k*z for k,z in c)==sum(k*z for k,z in a)]
    pairs.extend([(((10,1),(2,7)),((12,2),)),(((8,1),(4,4)),((12,2),)),(((9,1),(3,5)),((12,2),)),(((5,1),(7,3)),((12,2),))])
    rows=[line(c,a,i) for i,(c,a) in enumerate(pairs)]
    total=0
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td)
        for direction in 'ac':
            for D in (0,1,3,6,42):
                for args,suffix,excluded in [(['--hnf-mode','all'], '', set()),(['--hnf-mode','assigned'],'_assigned',{1,2}),(['--exclude-hnf','2,20'],'_exclude_2_20',{2,20}),(['--exclude-hnf','1,2,5,9,20'],'_exclude_1_2_5_9_20',{1,2,5,9,20})]:
                    expected=Counter(r for (c,a),r in zip(pairs,rows) if oracle(c,a,D,direction,excluded))
                    actual=run(exe,folder,direction,D,rows,args,suffix)
                    assert actual==expected,(direction,D,args,'missing',list((expected-actual).elements())[:8],'extra',list((actual-expected).elements())[:8])
                    if args==['--hnf-mode','all'] and baseline:
                        old=run(baseline,folder,direction,D,rows,[],'',threads=1)
                        assert old==actual
                    total+=len(rows)
                explicit_all=run(exe,folder,direction,D,rows,['--hnf-mode','all'],'',threads=1)
                assert explicit_all==Counter(r for (c,a),r in zip(pairs,rows) if oracle(c,a,D,direction,set()))
                assigned1=run(exe,folder,direction,D,rows,['--hnf-mode','assigned'],'_assigned',threads=1)
                assert assigned1==Counter(r for (c,a),r in zip(pairs,rows) if oracle(c,a,D,direction,{1,2}))
                assert run(exe,folder,direction,D,rows,[],'_assigned',threads=1)==assigned1
        # Invalid filtering must fail before producing an output file.
        for bad in (['local_balance_43_12_0_a','--exclude-hnf','53'],['local_balance_43_12_0_a','--hnf-mode','assigned','--exclude-hnf','2']):
            assert subprocess.run([str(exe),*bad],cwd=folder,capture_output=True).returncode==2
        assert not (folder/'result_44_12_0_a_assigned.txt').exists()
        assert len(subprocess.check_output([str(exe),'--list'],text=True).splitlines())==50
        # All 25 classes and both centres retain the explicit all behaviour.
        if baseline:
            for row in subprocess.check_output([str(exe),'--list'],text=True).splitlines():
                # CELL 7, N=4, center=a
                tok=row.replace(',','').split(); cell=int(tok[1]); n=int(tok[2].split('=')[1]); direction=tok[3].split('=')[1]
                job=f'local_balance_{cell}_{n}_0_{direction}'
                data=f'A{n}+2 | X{n}-2 ch={2*n} 1\nA{n}+1 | X{n}-2 ch={n} 2\n'
                (folder/(job+'.in')).write_text(data)
                name=folder/f'result_{cell}_{n}_0_{direction}.txt'
                outputs=[]
                for binary in (baseline,exe):
                    subprocess.run([str(binary),job,'--threads','1']+(['--hnf-mode','all'] if binary==exe else []),cwd=folder,check=True,capture_output=True,timeout=60)
                    outputs.append(name.read_bytes())
                assert outputs[0]==outputs[1],job
        # HNF 53 assigned has no exclusions; output uses separate suffix.
        job='local_balance_53_32_0_a'; (folder/(job+'.in')).write_text('A32+2 | X32-2 ch=64 1\n')
        for args in (['--hnf-mode','all'],[]): subprocess.run([str(exe),job,'--threads','1',*args],cwd=folder,check=True,capture_output=True,timeout=60)
        assert (folder/'result_53_32_0_a.txt').read_bytes()==(folder/'result_53_32_0_a_assigned.txt').read_bytes()
    print(f'PASS: {len(pairs)} compositions, both centres, five D values, four exclusion modes; {total} oracle comparisons; legacy registry and HNF 53 checked.')

if __name__=='__main__': main()
