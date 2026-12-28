#!/usr/bin/env python3
"""Direct stoichiometry input and legacy CLI equivalence (all CF32 parents)."""
import collections
import os
from pathlib import Path
import subprocess
import sys
import tempfile

PARENTS = {4:[7], 5:[14], 6:[18,19,21], 7:[24,25], 8:[27,29,30,31,35],
           9:[38,39,40], 10:[42], 12:[43,44,45,46], 13:[47], 14:[48],
           16:[49],20:[52],32:[53]}

def main():
    exe=str(Path(sys.argv[1]).resolve())
    calls=0
    def run(*args, expected=0, cwd):
        nonlocal calls
        calls+=1
        p=subprocess.run([exe,*map(str,args)], cwd=cwd, capture_output=True, text=True, timeout=120)
        assert p.returncode==expected,(args,p.returncode,p.stdout,p.stderr)
        return p.stdout+p.stderr
    def rows(path):
        return collections.Counter(path.read_text().splitlines())
    with tempfile.TemporaryDirectory(prefix='hnf cli test ') as folder:
        wd=Path(folder)
        comparisons=0
        for n,cells in PARENTS.items():
            lines=[f'A1+2 B{n-1}+2 | X{n}-2 ch={2*n} 1',
                   f'A{n//2}+2 B{n-n//2}+2 | X{n}-2 ch={2*n} 2']
            if n%2==0:
                lines.append(f'A{n//2}+1 B{n//2}+3 | X{n}-2 ch={2*n} 3')
            inp=wd/f'stoichiometry_21_32_{n}.txt'
            inp.write_text('\n'.join(lines)+'\n')
            original=inp.read_bytes()
            for center in 'ac':
                for mode in ('assigned','all','exact'):
                    options=[] if mode=='assigned' else ['--hnf-mode',mode]
                    # Batch uses exact same source path for every parent.
                    result=run(inp,'--cell','all','--delta',0,'--center',center,'--threads',2,*options,cwd=wd)
                    assert f'Batch completed: {len(cells)} parent calculations.' in result
                    actual=[int(line.split(': CELL ')[1]) for line in result.splitlines() if line.startswith('Batch ') and ': CELL ' in line]
                    assert actual==cells,(actual,cells)
                    for cell in cells:
                        new=wd/f'local_balance_21_32_{n}_{cell}_0_{center}_{mode}.txt'
                        batch=rows(new)
                        run(inp,'--cell',cell,'--delta',0,'--center',center,'--threads',1,*options,cwd=wd)
                        assert rows(new)==batch
                        legacy=wd/f'local_balance_{cell}_{n}_0_{center}.in'
                        legacy.write_bytes(original)
                        run(legacy,'--threads',1,*options,cwd=wd)
                        old_suffix='' if mode=='all' else '_'+mode
                        assert rows(wd/f'result_{cell}_{n}_0_{center}{old_suffix}.txt')==batch,(n,cell,center,mode)
                        comparisons+=1
            assert inp.read_bytes()==original
        # Explicit assigned, extensionless path, D>0, normalized manual IDs.
        inp=wd/'stoichiometry_21_32_12.txt'
        original=inp.read_bytes()
        for center in 'ac':
            run(inp.with_suffix(''),'--cell',43,'--delta',3,'--center',center,'--hnf-mode','assigned',cwd=wd)
            run(inp,'--cell',43,'--delta',3,'--center',center,'--exclude-hnf','2,1,2',cwd=wd)
            assert rows(wd/f'local_balance_21_32_12_43_3_{center}_assigned.txt')==rows(wd/f'local_balance_21_32_12_43_3_{center}_exclude_1_2.txt')
        # Valid common exclusion for a batch; per-parent manual names distinct.
        run(inp,'--cell','all','--delta',0,'--center','a','--exclude-hnf','1',cwd=wd)
        assert all((wd/f'local_balance_21_32_12_{c}_0_a_exclude_1.txt').is_file() for c in PARENTS[12])
        # Invalid settings must not create output or change any existing result.
        before={p.name:p.read_bytes() for p in wd.glob('local_balance_*.txt')}
        err_cases=[
            (inp,'--cell',53,'--delta',0,'--center','a'),
            (inp,'--cell',999,'--delta',0,'--center','a'),
            (inp,'--cell','all','--delta',0,'--center','a','--exclude-hnf','1,2'),
            (inp,'--cell',43,'--center','a'),
            (inp,'--cell',43,'--delta',-1,'--center','a'),
            (inp,'--cell',43,'--delta',0,'--center','z'),
            (inp,'--cell',43,'--cell','all','--delta',0,'--center','a'),
            (inp,'--cell',43,'--delta',0,'--center','a','--hnf-mode','all','--exclude-hnf','1'),
            (wd/'stoichiometry_21_108_12.txt','--cell','all','--delta',0,'--center','a'),
            (wd/'stoichiometry_2_32_12.txt','--cell','all','--delta',0,'--center','a'),
            (wd/'stoichiometry_21_32_11.txt','--cell','all','--delta',0,'--center','a'),
            (wd/'local_balance_43_12_0_a.in','--cell',43),
        ]
        for args in err_cases: run(*args,expected=2,cwd=wd)
        run(wd/'stoichiometry_31_32_12.txt','--cell',43,'--delta',0,'--center','a',expected=1,cwd=wd)
        assert before=={p.name:p.read_bytes() for p in wd.glob('local_balance_*.txt')}
        assert inp.read_bytes()==original
        # Component code preserved; different sets do not overwrite each other.
        another=wd/'stoichiometry_31_32_12.txt'
        another.write_text('A1+2 B1+2 C10+2 | X12-2 ch=24 1\n')
        run(another,'--cell',43,'--delta',0,'--center','a',cwd=wd)
        assert (wd/'local_balance_31_32_12_43_0_a_assigned.txt').exists()
        assert rows(wd/'local_balance_21_32_12_43_0_a_assigned.txt')==collections.Counter(original.decode().splitlines())
        # Hardlink alias protection (where supported).
        alias=wd/'local_balance_21_32_12_43_4_a_assigned.txt'
        try: os.link(inp,alias)
        except OSError: print('Hardlink check skipped: filesystem does not support hardlinks')
        else:
            run(inp,'--cell',43,'--delta',4,'--center','a',expected=2,cwd=wd)
            assert inp.read_bytes()==original
        print(f'PASS: {len(PARENTS)} N groups; {sum(map(len,PARENTS.values()))} parents; {comparisons} batch/single/legacy comparisons; {calls} CLI calls.')
        print('PASS: input unchanged; output names, both centers, assigned/all/exact/manual, D>0, invalid options and paths.')

if __name__=='__main__': main()
