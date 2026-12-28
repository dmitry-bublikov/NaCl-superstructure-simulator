#!/usr/bin/env python3
"""Independent FCC geometry, translation stabilizers, binary/mixed occupations.
Usage: python tests/test_hnf_all_filter_cli.py /path/to/find-local-balance
"""
from collections import Counter
from itertools import product, permutations, combinations
from pathlib import Path
import re, subprocess, tempfile, sys
from functools import lru_cache

ROOT=Path(__file__).resolve().parents[1]
# Catalogue matrices are input data; geometry/classification below is independent.
pat=r'\{(\d+),\s*(\d+),\s*\{\{\{([^}]+)\},\{([^}]+)\},\{([^}]+)\}\}\}\}'
cat={int(i):(int(n),tuple(tuple(map(int,r.split(','))) for r in (a,b,c))) for i,n,a,b,c in re.findall(pat,(ROOT.parent/'HNF_filter.cpp').read_text())}
assert len(cat)==55
parents=[53,52,49,48,47,43,44,45,46,42,38,39,40,27,29,30,31,35,24,25,18,19,21,14,7]
def cart(v):
    x,y,z=v;return (y+z,x+z,x+y)
def prim(v):
    x,y,z=v;return ((y+z-x)//2,(x+z-y)//2,(x+y-z)//2)
def red(v,h):
    v=list(v)
    for i in range(3):
        q=v[i]//h[i][i]
        for j in range(i,3):v[j]-=q*h[i][j]
    return tuple(v)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def rotate(v,p,s):
    x=cart(v);return prim(tuple(s[j]*x[p[j]] for j in range(3)))
sym=list(product(permutations(range(3)),product((-1,1),repeat=3)))
# Generate 6 cation neighbours from physical Cartesian octahedron, not stencil.
offsets=[prim(add((1,0,0),tuple(s if j==i else 0 for j in range(3)))) for i in range(3) for s in (-1,1)]
class Geometry:
    def __init__(self,parent):
        self.n,h=cat[parent];self.h=h;n=self.n
        sites=list(product(*(range(h[i][i]) for i in range(3))));self.sites=sites
        idx={s:i for i,s in enumerate(sites)}
        self.shift=[[idx[red(add(s,t),h)] for s in sites] for t in sites]
        self.neigh={d:[[idx[red(add(s,tuple(k*(1 if d=='a' else -1) for k in o)),h)] for o in offsets] for s in sites] for d in 'ac'}
        self.classes={}
        for id,(size,H) in cat.items():
            if n%size:continue
            for p,s in sym:
                if any(red(rotate(v,p,s),H)!=(0,0,0) for v in h):continue
                mask=sum(1<<j for j,v in enumerate(sites) if red(rotate(v,p,s),H)==(0,0,0))
                assert mask.bit_count()==n//size
                assert self.classes.setdefault(mask,id)==id
        self.covered=set(self.classes.values())
    @lru_cache(None)
    def layouts(self,k):
        out=[];n=self.n
        for comb in combinations(range(n),k):
            m=sum(1<<j for j in comb)
            stab=sum(1<<i for i,shift in enumerate(self.shift) if all((m>>j&1)==(m>>shift[j]&1) for j in range(n)))
            out.append((m,stab))
        return out
    @lru_cache(None)
    def rows(self,k,d):
        return [(m,s,tuple(sum(m>>j&1 for j in row) for row in self.neigh[d])) for m,s in self.layouts(k)]
    def oracle(self,c,a,D,d,exclude):
        neigh,cent=(c,a) if d=='a' else (a,c)
        z=neigh[0][1];dz=neigh[1][1]-z if len(neigh)==2 else 0
        k=neigh[1][0] if len(neigh)==2 else 0
        ck=cent[1][0] if len(cent)==2 else 0
        for m,s,counts in self.rows(k,d):
            sums=[6*z+dz*v for v in counts]
            lo=cent[0][1]; low=sum(1<<i for i,v in enumerate(sums) if lo==0 or abs(v-6*lo)<=D)
            full=(1<<self.n)-1
            if len(cent)==1:
                if low==full and self.classes[s] not in exclude:return True
                continue
            hi=cent[1][1];high=sum(1<<i for i,v in enumerate(sums) if hi==0 or abs(v-6*hi)<=D)
            if low|high!=full:continue
            mandatory=full^low
            if mandatory.bit_count()>ck or high.bit_count()<ck:continue
            for b,t in self.layouts(ck):
                if b&~high==0 and b&mandatory==mandatory and self.classes[s&t] not in exclude:return True
        return False

def line(c,a,tag):
    def side(x,letters,sign):return ' '.join(f'V{k} 0' if z==0 else f'{letters[i]}{k}{sign}{z}' for i,(k,z) in enumerate(x))
    return f'{side(c,"AB","+")} | {side(a,"XY","-")} ch={sum(k*z for k,z in c)} {tag}'
def run(exe,folder,p,n,d,D,rows,args,suffix,threads=2):
    job=f'local_balance_{p}_{n}_{D}_{d}';(folder/(job+'.in')).write_text('\n'.join(rows)+'\n')
    r=subprocess.run([str(exe),job,'--threads',str(threads),*args],cwd=folder,check=True,capture_output=True,text=True,timeout=120)
    return Counter((folder/f'result_{p}_{n}_{D}_{d}{suffix}.txt').read_text().splitlines())
def main():
    exe=Path(sys.argv[1]).resolve();seen=set();total=0
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td)
        for p in parents:
            G=Geometry(p);n=G.n;outside=G.covered & {54,55}; excluded=(G.covered&seen)|outside;seen|=G.covered-{54,55}
            pairs=[(((n,2),),((n,2),)),(((n,1),),((n,2),)),(((n,0),),((n,0),))]
            # Equal-charge species, charge contrast, vacancies, two mixed sublattices.
            for k in sorted({1,2,min(3,n//2),n//2 if n<=16 else 2}):
                if not 0<k<n:continue
                pairs += [(((n-k,2),(k,2)),((n,2),)),(((n-k,1),(k,3)),((n,2),)),(((n-k,2),(k,0)),((n-k,2),(k,0))),(((n,2),),((n-k,2),(k,2)))]
                if k<=2 and n<=20:pairs += [(((n-k,2),(k,3)),((n-k,2),(k,3))),(((n-k,2),(k,2)),((n-k,2),(k,2)))]
            # Avoid nonneutral cases: the specialized solver assumes global neutrality in some paths.
            pairs=[(c,a) for c,a in pairs if sum(k*z for k,z in c)==sum(k*z for k,z in a)]
            rows=[line(c,a,i) for i,(c,a) in enumerate(pairs)]
            lower=G.covered-{p};ids=','.join(map(str,sorted(lower)))
            modes=[(['--hnf-mode','exact'],'_exact',lower),([], '_assigned',excluded),(['--hnf-mode','all'],'',outside),(['--exclude-hnf',ids], '_exclude_'+'_'.join(map(str,sorted(lower))),lower)]
            for d in 'ac':
                for D in (0,3,42):
                    for args,suf,exc in modes:
                        want=Counter(r for (c,a),r in zip(pairs,rows) if G.oracle(c,a,D,d,exc))
                        got=run(exe,folder,p,n,d,D,rows,args,suf)
                        assert want==got,(p,d,D,args,list((want-got).elements()),list((got-want).elements()))
                        total+=len(rows)
            print(f'PASS HNF {p}, N={n}: {len(pairs)*24} comparisons',flush=True)
    assert len(seen)==53
    print(f'PASS {total} comparisons across 25 parents, both centres, 3 D values, default/all/exact/manual.')
if __name__=='__main__':main()
