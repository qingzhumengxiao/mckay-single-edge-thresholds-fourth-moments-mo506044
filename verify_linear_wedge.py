"""Exact checker for the uniform single-edge theorem for k>=8 and n>=9k.

Standard Python library. Keep verify_single_edge_lift.py and the JSON file
single-edge-linear-wedge.json in this directory. No numerical solver is used.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb,perm
from pathlib import Path
import json
from verify_single_edge_lift import AUT,key,quartic_types,rule

BASE=Path(__file__).resolve().parent

def mark(flag,S):return rule(tuple(S.index(v) if v in S else 4 for v in flag))
def realize(typ):
    l,m,*raw=typ
    new=iter(range(l,l+m))
    return tuple(range(l)),tuple(next(new) if i==l else i for i in raw)

def mobius_blocks(types):
    ids={x:i for i,x in enumerate(types)};blocks=[]
    for r in range(5):
        shapes=set()
        for length in (3,4):
            if length>=r:
                shapes.update(rule(x) for x in permutations(tuple(range(r))+(4,)*(length-r)))
        H=sorted(shapes,key=lambda p:(len(p),p));B={}
        for a in H:
            p=tuple(t if t<4 else 10+i for i,t in enumerate(a))
            for b in H:
                c=Counter()
                for s in range(r+1):
                    for subset in combinations(range(r),s):
                        q=tuple(t if t in subset else 20+i for i,t in enumerate(b))
                        c[ids[key(p,q)]]+=(-1)**(r-s)
                B[a,b]=dict(c)
        blocks.append((H,B))
    assert [len(H) for H,B in blocks]==[2,3,5,6,3]
    # Check the entrywise inverse transform on every orbit, on the entire
    # space of 28 Gram parameters rather than one proposed matrix.
    for i,t in enumerate(types):
        p,q=realize(t); overlap=tuple(sorted(set(p)&set(q)));c=Counter()
        for r in range(len(overlap)+1):
            for T in combinations(overlap,r):
                _,B=blocks[r];c.update(B[mark(p,T),mark(q,T)])
        assert {j:x for j,x in c.items() if x}=={i:1}
    return blocks

def rank_psd(mat):
    a=[[F(x) for x in row] for row in mat]
    assert all(a[i][j]==a[j][i] for i in range(len(a)) for j in range(i))
    rank=0
    while a:
        assert all(a[i][i]>=0 for i in range(len(a)))
        pivot=next((i for i in range(len(a)) if a[i][i]>0),None)
        if pivot is None:
            assert not any(any(row) for row in a)
            break
        other=[i for i in range(len(a)) if i!=pivot]
        a=[[a[i][j]-a[i][pivot]*a[j][pivot]/a[pivot][pivot] for j in other] for i in other]
        rank+=1
    return rank

def main():
    cert=json.loads((BASE/'single-edge-linear-wedge.json').read_text(encoding='utf-8'))
    assert cert['C']==9 and cert['k0']==8
    typ=[tuple(x) for x in cert['gram_types']];assert len(typ)==len(set(typ))==28
    rows=quartic_types(typ); blocks=mobius_blocks(typ)
    grid={(i,j) for i in range(9) for j in range(9-i)}
    matrices={};positive=0
    for row in cert['coefficients']:
        ij=row['i'],row['j'];den=int(row['denominator']);nums=list(map(int,row['numerators']))
        assert ij not in matrices and den>0 and len(nums)==len(typ)
        matrices[ij]=[F(x,den) for x in nums]
        for H,B in blocks:
            a=[[sum(v*nums[s] for s,v in B[i,j].items()) for j in H] for i in H]
            rank=rank_psd(a)
            if ij==(0,0):assert rank==len(H)
            positive+=rank
    assert set(matrices)==grid
    # The normalized target multiplied by D=(n-2)_6(n-2)_2 has total
    # polynomial degree <=8 in x=k-8,y=n-9k. Equality on this triangular
    # Newton grid therefore proves equality of all coefficients identically.
    for x,y in sorted(grid):
        k=8+x;n=9*k+y
        mult=[(comb(x,i)*comb(y,j),mat) for (i,j),mat in matrices.items() if i<=x and j<=y]
        q=[sum(m*mat[i] for m,mat in mult) for i in range(len(typ))]
        d=perm(n-2,6)*perm(n-2,2)
        rho=[F(perm(k-2,j),perm(n-2,j)) for j in range(7)]
        for u,order,terms,hist in rows:
            target=d*(sum(z*rho[i-2]*rho[j-2] for (i,j),z in terms)-order*rho[u-2])
            assert sum(v*q[i] for i,v in hist)==target,(x,y,u)
    print(f'Checked {len(rows)} coefficient orbits covering 31465 monomials, {len(grid)} interpolation grid points, {len(matrices)*len(blocks)} exact positive-semidefinite matrices, and {positive} positive pivots.')
    print('All five constant-term blocks are positive definite. The overlap inversion holds separately on each of the 28 abstract Gram entries.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('This verifier requires assertions')
    main()

