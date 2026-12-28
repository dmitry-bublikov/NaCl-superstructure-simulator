#!/usr/bin/env python3
"""Independent Cartesian brute-force test of labelled enumeration + CLI.
Run: python tests/test_gen_structures.py ./gen-structures [--old ./old-exe]
"""
import argparse, itertools as it, pathlib, re, subprocess as sp, tempfile
from collections import Counter
from math import prod
ROOT=pathlib.Path(__file__).resolve().parents[1]
PARENTS=[7,14,18,19,21,24,25,27,29,30,31,35,38,39,40,42,43,44,45,46,47,48,49,52,53]
EX={7:[1,2],14:[1],18:[1,3],19:[1,2,5],21:[1,2,6],24:[1],25:[1],27:[1,2,9],29:[1,3,10],30:[1,3,13],31:[1,2,3,9,11],35:[1,3,13],38:[1,5],39:[1,6],40:[1,5,6],42:[1,3],43:[1,2],44:[1,3,5,13],45:[1,3,13],46:[1,3,5,13],47:[1],48:[1,2],49:[1,2,3,8,11,13,34,55],52:[1,3,13],53:[54]}
CAT={}
for line in (ROOT.parent/'HNF_filter.cpp').read_text().splitlines():
    m=re.match(r'\s*\{(\d+), (\d+), \{\{\{(.*)\}\}\}\},',line)
    if m:
        a=list(map(int,re.findall(r'-?\d+',m[3])));CAT[int(m[1])]=(int(m[2]),[tuple(a[i:i+3]) for i in (0,3,6)])
assert set(PARENTS)<=CAT.keys() and len(CAT)==55

def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cart(v):x,y,z=v;return (y+z,x+z,x+y)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def topology(parent):
    n,h=CAT[parent];pts=[cart(t) for t in it.product(*(range(h[i][i]) for i in range(3)))];a,b,c=map(cart,h)
    cof=[cross(b,c),cross(c,a),cross(a,b)];det=dot(a,cof[0]);assert abs(det)==2*n
    def equiv(x,y):return all(dot(sub(x,y),q)%det==0 for q in cof)
    def index(p):return next(i for i,x in enumerate(pts) if equiv(p,x))
    shifts=[tuple(d if k==i else 0 for k in range(3)) for i in range(3) for d in (-1,1)]
    A=[[index(plus(plus(p,(1,0,0)),d)) for d in shifts] for p in pts]
    C=[[i for i,row in enumerate(A) for k in row if k==j] for j in range(n)]
    T=[[index(plus(p,t)) for p in pts] for t in pts]
    assert all(len(r)==6 for r in A+C)
    return A,C,T

def words(comp):
    n=sum(v[1] for v in comp);arr=['']*n
    def rec(k,free):
        if k==len(comp)-1:
            for i in free:arr[i]=comp[k][0]
            yield tuple(arr);return
        label,cnt,_=comp[k]
        for chosen in it.combinations(free,cnt):
            sel=set(chosen)
            for i in chosen:arr[i]=label
            yield from rec(k+1,[i for i in free if i not in sel])
    yield from rec(0,list(range(n)))
def brute(c,a,A,C,center,D):
    nc,cc,W=(c,a,A) if center=='a' else (a,c,C)
    nq={x:z for x,_,z in nc};cq={x:z for x,_,z in cc};other=list(words(cc));result=set()
    for x in words(nc):
        sums=[sum(nq[x[j]] for j in row) for row in W]
        for y in other:
            if all(not cq[t] or abs(s-6*cq[t])<=D for s,t in zip(sums,y)):
                result.add((x,y) if center=='a' else (y,x))
    return result

def fmt(c,a):
    def f(seq,sign):return ' '.join(f'{x}{n}{sign}{z}' if z else f'{x}{n} 0' for x,n,z in seq)
    return f(c,'+')+' | '+f(a,'-')+' ch='+str(sum(n*z for x,n,z in c))+' 17'
def run(exe,path,*flags,ok=True):
    r=sp.run([exe,str(path),*flags],capture_output=True,text=True,timeout=60)
    assert (r.returncode==0)==ok,(r.args,r.stdout,r.stderr)
    return r.stdout

def parse_components(st):
    c,a=st.split('|');a=a.split('ch=')[0]
    def side(x):
        return [(label,int(n),abs(int(z))) for label,n,z in re.findall(r'([A-Z])(\d+)([+-]\d+|\s+0)',x) if int(n)]
    return side(c),side(a)
def needs_ids(c,a):return any(len({z for _,_,z in v})!=len(v) for v in (c,a))
def id_number(label,cat):return 0 if label=='V' else ord(label)-ord('A' if cat else 'X')+1

def class_masks(parent):
    n,h=CAT[parent];pts=[cart(t) for t in it.product(*(range(h[i][i]) for i in range(3)))];basis=list(map(cart,h));out={}
    for ident,(m,g) in CAT.items():
        if n%m:continue
        aa,bb,cc=map(cart,g)
        cof=[cross(bb,cc),cross(cc,aa),cross(aa,bb)];det=dot(aa,cof[0])
        for perm in it.permutations(range(3)):
            for signs in it.product((-1,1),repeat=3):
                def inside(v):
                    w=tuple(v[perm[i]]*signs[i] for i in range(3))
                    return all(dot(w,q)%det==0 for q in cof)
                if not all(map(inside,basis)):continue
                mask=tuple(i for i,v in enumerate(pts) if inside(v))
                assert len(mask)*m==n
                assert out.setdefault(mask,ident)==ident
    return out
from functools import lru_cache
class_masks=lru_cache(None)(class_masks)
topology=lru_cache(None)(topology)

def readout(path):
    # Decode numbers using only the filename and verify the exact file grammar.
    stem=path.stem;prefix,cs,an=stem.split('__');ids=an.endswith('_ids')
    if ids:an=an[:-4]
    parent=int(prefix.split('_')[3]);n=CAT[parent][0]
    def side(s):
        parts=[]
        for t in s.split('_'):
            m=re.fullmatch(r'([A-Z])(\d+)([+-]\d+|q0)',t);assert m,t
            x,k,z=m.groups();parts.append((x,int(k),0 if z=='q0' else abs(int(z))))
        return parts
    c,a=side(cs),side(an);assert ids==needs_ids(c,a)
    cv={id_number(x,True) if ids else z:x for x,k,z in c};av={id_number(x,False) if ids else z:x for x,k,z in a}
    T=topology(parent)[2];classes=class_masks(parent);data={}
    for l in path.read_text().splitlines():
        assert re.fullmatch(r'\d+(?: \d+)* \| \d+(?: \d+)*',l),l
        left,right=l.split(' | ');x=tuple(cv[int(v)] for v in left.split());y=tuple(av[int(v)] for v in right.split());assert len(x)==len(y)==n
        assert Counter(x)=={k:m for k,m,z in c} and Counter(y)=={k:m for k,m,z in a}
        key=x,y;assert key not in data
        mask=tuple(i for i,perm in enumerate(T) if all(x[j]==x[k] and y[j]==y[k] for k,j in enumerate(perm)))
        data[key]=classes[mask]
    return data

def input_path(tmp,p,n,D,center,mode):return tmp/f'local_balance_22_32_{n}_{p}_{D}_{center}_{mode}.txt'
def outpath(path,st=None,legacy=False):
    if st is None:st=path.read_text(encoding='utf-8-sig').splitlines()[0]
    c,a=parse_components(st)
    def key(side,sign):return '_'.join(f'{x}{n}'+('q0' if z==0 else f'{sign}{z}') for x,n,z in sorted(side))
    return path.with_name(path.stem.removeprefix('local_balance_')+'__'+key(c,'+')+'__'+key(a,'-')+('_legacy' if legacy else '_ids' if needs_ids(c,a) else '')+'.txt')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('exe');ap.add_argument('--old');args=ap.parse_args();exe=str(pathlib.Path(args.exe).resolve());old=str(pathlib.Path(args.old).resolve()) if args.old else None
    calls=0;configs=0
    with tempfile.TemporaryDirectory() as t:
        tmp=pathlib.Path(t)
        for p in PARENTS:
            n,_=CAT[p];A,C,T=topology(p)
            cases=[([('A',n-1,2),('B',1,3)],[('X',n-1,2),('Y',1,3)]),([('A',n-1,2),('V',1,0)],[('X',n-1,2),('V',1,0)]),([('A',n-1,2),('B',1,2)],[('X',n-1,2),('Y',1,2)]),([('A',n-2,2),('B',1,1),('C',1,3)],[('X',n,2)])]
            if n%2==0 and n<=14:cases.append(([('A',n//2,1),('B',n//2,3)],[('X',n,2)]))
            if n<=8:cases.append(([('A',n-2,2),('B',2,2)],[('X',n-2,2),('Y',2,2)]))
            for c,a in cases:
                for center in 'ac':
                    for D in (0,1,6):
                        expected=brute(c,a,A,C,center,D);f=input_path(tmp,p,n,D,center,'all');f.write_text(fmt(c,a)+'\n');run(exe,f,'--threads','3','--overwrite');actual=readout(outpath(f));calls+=1;configs+=len(actual)
                        expected={k for k in expected if class_masks(p)[tuple(i for i,perm in enumerate(T) if all(k[0][j]==k[0][u] and k[1][j]==k[1][u] for u,j in enumerate(perm))) ]<=53}
                        assert set(actual)==expected,(p,center,D,c,a,len(actual),len(expected))
                        for (x,y),id in actual.items():
                            repeat=sum(all(x[j]==x[i] and y[j]==y[i] for i,j in enumerate(perm)) for perm in T)
                            assert CAT[id][0]*repeat==n,(p,id,repeat)
                        f=input_path(tmp,p,n,D,center,'assigned');f.write_text(fmt(c,a)+'\n');run(exe,f,'--threads','2','--overwrite');kept=readout(outpath(f));calls+=1
                        assert kept=={k:v for k,v in actual.items() if v not in EX[p]},(p,center,D)
                        f=input_path(tmp,p,n,D,center,'exact');f.write_text(fmt(c,a)+'\n');run(exe,f,'--threads','2','--overwrite');exact=readout(outpath(f));calls+=1
                        assert exact=={k:v for k,v in actual.items() if v==p},(p,center,D)
            print('PASS parent',p,flush=True)
        print(f'PASS {calls} independent/assigned/exact CLI comparisons, {configs} raw configurations checked')
        known=[(43,12,'A6+1 B6+3 | X12-2 ch=24',20,18),(43,12,'A10+1 B2+7 | X12-2 ch=24',6,6),(53,32,'A16+1 B16+3 | X32-2 ch=64',140,140),(53,32,'A10+1 B12+2 C10+3 | X32-2 ch=64',2112,2112),(53,32,'A8+1 B2+2 C8+3 D7+4 V7 0 | X32-2 ch=64',11520,11520)]
        for p,n,st,raw,kept in known:
            f=input_path(tmp,p,n,0,'a','assigned');f.write_text(st+'\n');s=run(exe,f,'--count-only','--threads','4');assert f'Locally balanced: {raw}\n' in s and f'Retained: {kept}\n' in s
            print(f'PASS known HNF {p}: {raw}/{kept}')
        f=input_path(tmp,43,12,0,'a','exclude_1_2_5_9_20');f.write_text(known[0][2]+'\n');assert 'Retained: 0\n' in run(exe,f,'--count-only')
        f=input_path(tmp,43,12,0,'a','assigned');st1,st2=known[0][2],known[1][2]
        f.write_text('\ufeff'+st1+' 3\n\n'+st2+' 5\nB6+3 A6+1 | X12-2 ch=24 999\n',encoding='utf-8');original=f.read_bytes()
        p1,p2=outpath(f,st1),outpath(f,st2)
        assert p1.name=='22_32_12_43_0_a_assigned__A6+1_B6+3__X12-2.txt'
        s=run(exe,f,'--count-only');assert 'Retained: 18\n' in s and 'Retained: 6\n' in s and 'Compositions processed: 2; duplicate rows skipped: 1' in s
        assert 'Retained: 6\n' in run(exe,f,'--line','3','--count-only')
        s=run(exe,f,'--overwrite');assert 'Retained: 18\n' in s and 'Retained: 6\n' in s;assert f.read_bytes()==original
        assert len(readout(p1))==18 and len(readout(p2))==6
        assert all(len(row.split())==25 for row in p1.read_text().splitlines())
        assert all(set(row.split(' | ')[0].split())=={'1','3'} and set(row.split(' | ')[1].split())=={'2'} for row in p1.read_text().splitlines())
        v1,v2=readout(p1),readout(p2)
        run(exe,f,'--all','--overwrite');assert readout(p1)==v1 and readout(p2)==v2
        run(exe,f,'--line','3','--overwrite');assert readout(p2)==v2 and readout(p1)==v1
        run(exe,f,ok=False)
        p1.unlink();run(exe,f,ok=False);assert not p1.exists() and p2.exists()
        fv=input_path(tmp,7,4,0,'a','all');fv.write_text('A2+2 B1+2 V1 0 | X3-2 V1 0 ch=6\n');run(exe,fv,'--overwrite')
        assert outpath(fv).name.endswith('__A2+2_B1+2_V1q0__V1q0_X3-2_ids.txt') and outpath(fv).exists()
        fz=input_path(tmp,43,12,0,'a','exclude_1_2_5_9_20');fz.write_text(st1+'\n');run(exe,fz,'--overwrite');assert outpath(fz).read_bytes()==b''
        for st in ['A12+1 | X12-2','A6+1 A6+3 | X12-2','A11+2 | X12-2']:
            f.write_text(st+'\n');run(exe,f,'--count-only',ok=False)
        f.write_text(known[0][2]+'\n');s=run(exe,f,'--overwrite','--threads','1');a=readout(outpath(f));run(exe,f,'--overwrite','--threads','8');assert a==readout(outpath(f));run(exe,f,ok=False)
        print('PASS per-composition files, default batch, duplicate rows, BOM, selection, count-only, manual filter, invalid inputs, overwrite preflight and thread equivalence')
        if old:
            for p,n,st,raw,_ in known[2:4]:
                f=input_path(tmp,p,n,0,'a','all');f.write_text(st+'\n');run(exe,f,'--legacy-output','--overwrite','--threads','4');new=outpath(f,legacy=True)
                (tmp/'for_generator_21_12_0.txt').write_text(st+'\n');r=sp.run([old],cwd=tmp,input='21_12_0\n',text=True,capture_output=True,timeout=60);assert r.returncode==0,r.stderr
                oldrows=[tuple(map(int,l.split())) for l in (tmp/'structuries_21_12_0.txt').read_text().splitlines()];newrows=[tuple(map(int,l.split())) for l in new.read_text().splitlines()];assert len(oldrows)==len(newrows)==raw and set(oldrows)==set(newrows);print('PASS identical legacy configuration sets:',raw)
if __name__=='__main__':main()
