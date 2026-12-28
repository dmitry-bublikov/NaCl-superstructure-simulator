#!/usr/bin/env python3
"""Regression: out-of-envelope periods are detected but never written.
Run from project root: python tests/test_cf32_scope.py ./find-local-balance ./gen-structures
"""
from pathlib import Path
import subprocess, sys, tempfile

flb, gen = (str(Path(x).resolve()) for x in sys.argv[1:3])
with tempfile.TemporaryDirectory() as td:
    folder = Path(td)
    for parent, n, extra, expected in [(53,32,54,{'all':480,'assigned':480,'exact':384,'exclude_1':480}),
                                       (49,16,55,{'all':112,'assigned':104,'exact':96,'exclude_1':112})]:
        st=f'A{n-2}+2 B2+2 | X{n}-2 ch={2*n}'
        src=folder/f'stoichiometry_21_32_{n}.txt'
        src.write_text(st+'\n')
        for center in 'ac':
            for mode, count in expected.items():
                opts=['--exclude-hnf','1'] if mode=='exclude_1' else ['--hnf-mode',mode]
                r=subprocess.run([flb,str(src),'--cell',str(parent),'--delta','0','--center',center,'--threads','2',*opts],capture_output=True,text=True,check=True,timeout=60)
                inp=folder/f'local_balance_21_32_{n}_{parent}_0_{center}_{mode}.txt'
                assert inp.read_text().strip()==st,(parent,center,mode,r.stdout)
                r=subprocess.run([gen,str(inp),'--threads','2'],capture_output=True,text=True,check=True,timeout=60)
                assert f'Locally balanced: {n*(n-1)//2}\n' in r.stdout
                assert f'HNF {extra}: {n//2} balanced, 0 retained\n' in r.stdout
                assert f'Retained: {count}\n' in r.stdout
                fn=folder/f'21_32_{n}_{parent}_0_{center}_{mode}__A{n-2}+2_B2+2__X{n}-2_ids.txt'
                rows=fn.read_text().splitlines(); assert len(rows)==len(set(rows))==count
                print(f'PASS HNF {parent} center {center} {mode}: {count} retained; HNF {extra}: 0 retained')
print('PASS mandatory geometric scope for both programs, 16 full pipeline cases.')
