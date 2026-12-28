#!/usr/bin/env python3
"""Validate complete even-key period catalogue integration, both centers and all modes.
The offline generator exhaustively establishes class masks; this test checks the
real CLI's key packing, mode selection, mandatory geometric scope and fallback.
Run from anywhere: python test_hnf53_period_catalog_cli.py /path/to/find-local-balance
"""
from collections import Counter
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
exe = str(Path(sys.argv[1]).resolve())
old = (root/'HNF/HNF_53_a_strict_catalog.h').read_text()
keys = [int(x, 16) for x in re.findall(r'0x([0-9A-F]+)ULL', old)]
periods = [(int(k,16), int(m,16)) for k,m in re.findall(
    r'\{0x([0-9A-F]+)ULL, 0x([0-9A-F]+)ULL\}',
    (root/'HNF/HNF_53_period_catalog.h').read_text())]
odd = sum(1 << (6*q) for q in range(10))
assert len(keys)==223701 and len(periods)==13150
assert [k for k,m in periods]==[k for k in keys if not k & odd]
assert sum(m == 1<<54 for _,m in periods)==5
assert all(m and not m >> 55 for _,m in periods)
assert sum(not (m & (1<<53)) for _,m in periods)==15


def unpack(k):
    c = [(k >> (6*q)) & 63 for q in range(7)]
    c += [32-sum(c)]
    a = [(k >> (42+6*q)) & 63 for q in range(3)]
    a += [32-sum(a)]
    assert min(c+a)>=0 and sum(i*n for i,n in enumerate(c))==sum(i*n for i,n in enumerate(a))
    return c,a


def line(c,a,tag):
    def side(hist, letters, sign):
        return ' '.join((f'V{n} 0' if q==0 else f'{letters[q-1]}{n}{sign}{q}') for q,n in enumerate(hist) if n)
    return f'{side(c,"ABCDEFG","+")} | {side(a,"XYZ","-")} ch={sum(i*n for i,n in enumerate(c))} {tag}'


def run(folder, direction, mode, opts, data, expected, fallback=False):
    stem = f'local_balance_53_32_0_{direction}'
    src = folder/(stem+'.in')
    src.write_text('\n'.join(data)+'\n')
    r = subprocess.run([exe,str(src),'--threads','4',*opts],capture_output=True,text=True,check=True,timeout=120)
    result = folder/(f'result_53_32_0_{direction}'+mode+'.txt')
    assert Counter(result.read_text().splitlines())==Counter(expected),(direction,mode,r.stdout[-1800:])
    assert f'HNF witness searches: {1 if fallback else 0}\n' in r.stdout,(direction,mode,r.stdout[-1800:])
    return len(expected)


# All even histograms and an odd sample in the a direction. The c direction
# covers ALL 110 strict keys (independent parity-trie verification is in C++).
period_map = dict(periods)
all_c = [(k,period_map.get(k,1<<53)) for k in keys if not any(unpack(k)[0][4:])]
assert len(all_c)==110
odd_sample = [k for k in keys if k & odd][::811]
all_a = periods + [(k,1<<53) for k in odd_sample]
count=0
with tempfile.TemporaryDirectory() as td:
    folder = Path(td)
    for direction, rows in [('a',all_a),('c',all_c)]:
        data=[]
        for i,(k,m) in enumerate(rows):
            c,a=unpack(k)
            if direction=='c': c,a=a,c[:4]
            data.append(line(c,a,i+1))
        for name,opts,excluded in [
            ('',['--hnf-mode','all'],{54}),
            ('_assigned',['--hnf-mode','assigned'],{54}),
            ('_exact',['--hnf-mode','exact'],set(range(1,55))-{53}),
            ('_exclude_53',['--exclude-hnf','53'],{53,54}),
            ('_exclude_8_12_53',['--exclude-hnf','8,12,53'],{8,12,53,54}),
        ]:
            allowed = ((1<<54)-1) & ~sum(1<<j for j in excluded)
            expected = [l for l,(_,m) in zip(data,rows) if m & allowed]
            n = run(folder,direction,name,opts,data,expected)
            count += len(data)
            print(f'PASS {direction} {name or "all"}: {n}/{len(data)} retained; no witness searches')
    # Equal-charge species must NOT use the charge-only period table: the
    # underlying charges are uniform but distinct labels can break translation.
    data=['A30+2 B2+2 | X32-2 ch=64 1']
    for d in 'ac':
        n=run(folder,d,'_exact',['--hnf-mode','exact'],data,data,True)
        count+=len(data)
        print(f'PASS {d} exact isovalent fallback')
print(f'PASS {count} CLI row/mode comparisons')
