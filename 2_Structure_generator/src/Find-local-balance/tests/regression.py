#!/usr/bin/env python3
"""Compare the original and modular HNF 53 executables (Python 3, stdlib only).
Usage: python tests/regression.py /path/to/original /path/to/find-local-balance [a|c]
The original executable must implement its original interactive interface.
All test data/output are generated in a temporary directory.
"""
import collections
import itertools
import pathlib
import random
import re
import subprocess
import sys
import tempfile


def format_line(c, a, tag):
    cs = ' '.join(f'V{c[q]} 0' if q == 0 else f'{chr(64+q)}{c[q]}+{q}'
                  for q in sorted(c) if c[q])
    az = ' '.join(f'V{a[q]} 0' if q == 0 else f'{"XYZ"[q-1]}{a[q]}-{q}'
                  for q in sorted(a) if a[q])
    return f'{cs} | {az} ch={sum(q*n for q,n in c.items())} {tag}'


def compare(p, old, new, lines, d, direction):
    data = '\n'.join(lines) + '\n'
    (p / 'stoichiometry_84_32_32.txt').write_text(data)
    job = f'local_balance_53_32_{d}_{direction}'
    result = f'result_53_32_{d}_{direction}.txt'
    (p / (job+'.in')).write_text(data)
    results = []
    for cmd, stdin, name in [
        ([old], f'84\n{d}\n', f'local_balance_84_{d}.txt'),
        ([new, job, '--threads', '1', '--hnf-mode', 'all'], None, result),
        ([new, job+'.in', '--threads', '4', '--hnf-mode', 'all'], None, result)
    ]:
        out = p / name
        if out.exists():
            out.unlink()
        subprocess.run(cmd, input=stdin, text=True, cwd=p, capture_output=True,
                       check=True, timeout=120)
        results.append(collections.Counter(out.read_text().splitlines()))
    if not results[0] == results[1] == results[2]:
        raise AssertionError(f'D={d}: accepted line multisets differ')
    return sum(results[0].values())


def main():
    if len(sys.argv) not in (3,4):
        raise SystemExit(__doc__)
    old, new = (str(pathlib.Path(s).resolve()) for s in sys.argv[1:3])
    direction = sys.argv[3] if len(sys.argv)==4 else "a"
    assert direction in ("a","c")
    source = pathlib.Path(__file__).resolve().parents[1] / 'HNF' / 'HNF_53_a.cpp'
    block = source.read_text().split('static const int OCTAHEDRA[N_OCT][OCT_SIZE] = {')[1].split('};')[0]
    octs = [list(map(int, re.findall(r'\d+', a))) for a in re.findall(r'\{([^}]+)\}', block)]
    assert len(octs) == 32 and all(len(o) == 6 for o in octs)
    if direction == "c":
        octs = [[i for i,o in enumerate(octs) if j in o] for j in range(32)]
    rng = random.Random(53032)
    with tempfile.TemporaryDirectory(prefix='hnf53-regression-') as tmp:
        p = pathlib.Path(tmp)
        for d in range(4):
            cases = []
            def add(c, a):
                cases.append(format_line(c, a, len(cases)+1))
            for c,a in [({1:16,3:16},{2:32}),({1:10,2:12,3:10},{2:32}),
                        ({1:8,2:2,3:8,4:7,0:7},{2:32}),({0:32},{0:32}),
                        ({2:32},{2:32}),({1:32},{2:32}),({0:1,2:31},{2:32}),
                        ({0:6,2:26},{0:1,2:31}),({2:31,3:1},{2:31,3:1}),
                        ({2:32},{0:1,2:31}),({1:32},{1:16,2:16})]:
                add(c,a)
            for _ in range(50):
                base = rng.randint(1,3)
                q = [base]*32
                for i in rng.sample(range(32),rng.randint(1,3)):
                    q[i] = rng.choice([0,base-1,min(base+1,3 if direction=='c' else 7)])
                neighbors = collections.Counter(q)
                centers = collections.Counter()
                for o in octs:
                    total = sum(q[i] for i in o)
                    allowed = [z for z in range(1,4 if direction=="a" else 8) if abs(total-6*z)<=d]
                    z = rng.choice(allowed) if allowed and rng.random()>.08 else 0
                    centers[z] += 1
                if direction == "a":
                    add(neighbors,centers); add(neighbors,{base:32})
                else:
                    add(centers,neighbors); add({base:32},neighbors)
            for line in cases[:30]:
                cases.append(line.rsplit(' ',1)[0]+f' {len(cases)+1}')
            count = len(cases)
            cases.extend(['invalid line','A31+2 | Y32-2 ch=62 999',
                          'A32+2 | Y31-2 ch=64 1000',''])
            accepted = compare(p, old, new, cases, d, direction)
            print(f'D={d}: {count} test records, {accepted} accepted; exact match (1/4 threads)')
        lines = []
        for m in (1,2,3):
            for k in (1,2,3):
                for qs in itertools.combinations(range(8 if direction=="a" else 4),k):
                    for cuts in itertools.combinations(range(1,32),k-1):
                        n = [b-a for a,b in zip((0,)+cuts,cuts+(32,))]
                        if sum(q*c for q,c in zip(qs,n)) != 32*m:
                            continue
                        lines.append(format_line(dict(zip(qs,n)),{m:32},len(lines)+1))
        accepted = compare(p,old,new,lines,0,direction)
        print(f'Uniform D=0: {len(lines)} neutral 1-3 class compositions, {accepted} accepted; exact match')
        # Existing legacy-named input must still be rejected before calculation.
        (p / 'local_balance_53_32_0.in').write_text('A32+2 | Y32-2 ch=64 1\n', encoding='utf-8')
        for args in [['local_balance_999_4_0_a'],['local_balance_53_16_0_a'],
                     ['local_balance_53_32_-1_a'],['local_balance_53_32_0_a','--threads','0'],
                     ['local_balance_53_32_0'],['local_balance_53_32_0.in'],
                     ['local_balance_53_32_0_x']]:
            z = subprocess.run([new]+args,cwd=p,capture_output=True,timeout=10)
            assert z.returncode == 2, args
        print('Invalid CELL/N/D/thread/direction arguments rejected. All regression tests passed.')


if __name__ == '__main__':
    main()
