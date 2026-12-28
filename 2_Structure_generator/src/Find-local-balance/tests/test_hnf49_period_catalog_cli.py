#!/usr/bin/env python3
"""Check real HNF49 CLI against exact period table + independent existence oracle."""
from collections import Counter
from pathlib import Path
import re, subprocess, sys, tempfile
root=Path(__file__).resolve().parents[1]
exe=str(Path(sys.argv[1]).resolve())
periods={int(k,16):int(m,16) for k,m in re.findall(r'\{0x([0-9A-F]+)ULL, 0x([0-9A-F]+)ULL\}',(root/'HNF/HNF_49_period_catalog.h').read_text())}
assert len(periods)==420
odd=sum(1<<(6*q) for q in range(10))
def key(c,a):return sum(c.count(str(q))<<(6*q) for q in range(7))+sum(a.count(str(q))<<(42+6*q) for q in range(3))
def row(c,a,i):
    def side(x,letters,sign):return ' '.join(f'V{n} 0' if q=='0' else f'{letters[int(q)-1]}{n}{sign}{q}' for q,n in sorted(Counter(x).items()))
    return f'{side(c,"ABCDEFG","+")} | {side(a,"XYZ","-")} ch={sum(map(int,c))} {i}'
rows=[[],[]];keys=set()
for line in (root/'tests/HNF_49_oracle.txt').read_text().splitlines():
    if not line.startswith('strict '):continue
    _,d,c,a=line.split();d=int(d);k=key(a,c) if d else key(c,a)
    if not d:keys.add(k)
    m=(1<<49) if k&odd else periods[k]
    rows[d].append((row(c,a,len(rows[d])+1),m))
assert set(periods)=={k for k in keys if not k&odd}
assert list(map(len,rows))==[2081,32]
count=0
with tempfile.TemporaryDirectory() as td:
    folder=Path(td)
    for d,rr in zip('ac',rows):
        src=folder/f'local_balance_49_16_0_{d}.in';src.write_text('\n'.join(l for l,m in rr)+'\n')
        for suffix,opts,ex in [('', ['--hnf-mode','all'],{55}),('_assigned',['--hnf-mode','assigned'],{1,2,3,8,11,13,34,55}),('_exact',['--hnf-mode','exact'],set(range(1,56))-{49}),('_exclude_49',['--exclude-hnf','49'],{49,55})]:
            allowed=((1<<54)-1)&~sum(1<<j for j in ex)
            expected=Counter(l for l,m in rr if m&allowed)
            r=subprocess.run([exe,str(src),'--threads','4',*opts],capture_output=True,text=True,check=True,timeout=120)
            assert 'HNF witness searches: 0\n' in r.stdout,r.stdout[-1800:]
            got=Counter((folder/f'result_49_16_0_{d}{suffix}.txt').read_text().splitlines())
            assert got==expected,(d,suffix)
            count+=len(rr);print(f'PASS HNF49 {d} {suffix or "all"}: {sum(got.values())}/{len(rr)} retained; no witness searches')
print(f'PASS {count} CLI row/mode comparisons')
