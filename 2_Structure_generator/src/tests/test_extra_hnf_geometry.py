#!/usr/bin/env python3
"""Independent exact check of the geometric envelope and extra periods.
Cartesian vectors are expressed in units a0/2. Signed cubic symmetry
preserves the bounding box criterion, so one representative suffices.
"""
from itertools import product, combinations

H = {53: ((2,2,2),(0,4,0),(0,0,4)),
     54: ((1,1,1),(0,4,0),(0,0,4)),
     49: ((1,0,3),(0,2,4),(0,0,8)),
     55: ((1,0,3),(0,1,6),(0,0,8))}

def reduce(v, h):
    v = list(v)
    for i in range(3):
        q = v[i] // h[i][i]
        for j in range(i,3):
            v[j] -= q*h[i][j]
    return tuple(v)

def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])

def bases(h,bound):
    vectors=[]
    for x,y,z in product(range(-bound,bound+1),repeat=3):
        v=(x,y,z)
        if not any(v) or sum(v)%2 or next(i for i in v if i)<0:
            continue
        u=((y+z-x)//2,(x+z-y)//2,(x+y-z)//2)
        if reduce(u,h)==(0,0,0): vectors.append((v,u))
    n=abs(det(*h))
    count=0
    for abc in combinations(vectors,3):
        if max(sum(abs(a[0][i]) for a in abc) for i in range(3))<=bound and abs(det(*(a[1] for a in abc)))==n:
            count+=1
    return count

for parent,extra in [(53,54),(49,55)]:
    assert all(reduce(v,H[extra])==(0,0,0) for v in H[parent])
    assert abs(det(*H[parent]))==2*abs(det(*H[extra]))
    assert bases(H[parent],4)>0
    assert bases(H[extra],4)==0
    print(f'PASS HNF {extra}: N={abs(det(*H[extra]))}, lattice contains HNF {parent} with index 2; no basis in CF32 envelope.')
assert bases(H[54],5)==0 and bases(H[54],6)>0
assert bases(H[55],5)>0
print('PASS: minimum maximum Cartesian span: HNF 54 = 3a0; HNF 55 = 2.5a0.')
