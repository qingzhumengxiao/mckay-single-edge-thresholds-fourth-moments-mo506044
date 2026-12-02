"""Exact finite part of the proof of the single-edge threshold for triples.

Python standard library only. Inputs are the 28 integers in the certificate.
We check every coefficient of a quartic polynomial up to relabeling, followed
by a fraction-free Sylvester test on an integer matrix. No numeric solver or
floating-point calculation is needed.
"""
import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path

BASE = Path(__file__).resolve().parent
V = 13
cert = json.loads((BASE / "triple-13-certificate.json").read_text(encoding="utf-8"))
assert cert["denominator"] == 1
coeffs = {tuple(row["type"]):row["numerator"] for row in cert["gram"]}
assert len(coeffs) == 28

def as_flag(e, f):
    """Tuple of distinct vertices for an unordered pair of distinct edges."""
    overlap = set(e) & set(f)
    if len(overlap) == 1:
        return (next(iter(overlap)), *sorted(set(e) ^ set(f)))
    assert not overlap
    return tuple(x for edge in sorted([e, f]) for x in edge)

def autos(length):
    for p in permutations(range(length)):
        if length == 3 and p[0] == 0:
            yield p
        elif length == 4 and set(p[:2]) in ({0,1}, {2,3}):
            yield p
AUT = {k:tuple(autos(k)) for k in (3,4)}

def overlap_map(p,q):
    return tuple(p.index(v) if v in p else len(p) for v in q)

@lru_cache(maxsize=None)
def canonical_ordered(n,m,overlap):
    candidates=[]
    for pi in AUT[n]:
        for qi in AUT[m]:
            vals=tuple(pi.index(overlap[i]) if overlap[i] != n else n for i in qi)
            candidates.append((n,m,*vals))
    return min(candidates)

def entry(p,q):
    n,m=len(p),len(q)
    k=min(canonical_ordered(n,m,overlap_map(p,q)),canonical_ordered(m,n,overlap_map(q,p)))
    return coeffs[k]

def test_polynomial():
    # Four edges occupy at most eight vertices. Representatives on the first
    # eight therefore test every coefficient in thirteen vertices.
    edges=list(combinations(range(8),2))
    count=0
    def G(e,f):
        if e==f: return V-2
        return int(not set(e).isdisjoint(f))
    for monomial in combinations_with_replacement(edges,4):
        terms=set(permutations(monomial))
        union_size=len(set(x for edge in monomial for x in edge))
        triangles={2:V-2,3:1}.get(union_size,0)
        target=sum(G(a,b)*G(c,d) for a,b,c,d in terms) - (V-2)*len(terms)*triangles
        Gram_terms=set()
        for a,b,c,d in terms:
            if a!=b and c!=d:
                Gram_terms.add((as_flag(a,b),as_flag(c,d)))
        got=sum(entry(p,q) for p,q in Gram_terms)
        assert target==got,(monomial,target,got)
        count+=1
    return count

def fixed_orbits():
    # Permutations fixing 0,1,2,3 can permute all other labels arbitrarily.
    # Flag vertices are distinct, so each other vertex may be marked 4.
    classes=defaultdict(list)
    for e,f in combinations(combinations(range(V),2),2):
        p=as_flag(e,f)
        key=(len(p),min(tuple(min(4,p[i]) for i in a) for a in AUT[len(p)]))
        classes[key].append(p)
    return [classes[k] for k in sorted(classes)]

def fixed_matrix():
    orbits=fixed_orbits()
    return [[len(row)*sum(entry(row[0],q) for q in col) for col in orbits] for row in orbits]

def sylvester(a):
    """Bareiss elimination; each successive pivot is a leading minor."""
    n=len(a)
    assert all(a[i][j]==a[j][i] for i in range(n) for j in range(i))
    last=1
    pivots=[]
    for k in range(n):
        pivot=a[k][k]
        assert pivot>0,(k,pivot)
        pivots.append(pivot)
        for i in range(k+1,n):
            for j in range(i,n):
                num=a[i][j]*pivot-a[i][k]*a[k][j]
                q,r=divmod(num,last)
                assert r==0
                a[i][j]=q
                a[j][i]=q
        last=pivot
    return pivots

def main():
    tests=test_polynomial()
    mat=fixed_matrix()
    pivots=sylvester(mat)
    print('Verified quartic coefficients on eight labels:',tests)
    print('All positive leading minors:',len(pivots))
    print('Final determinant:',pivots[-1])
    print('For v=12: 10*41409360 > 20340^2:',10*41409360>20340**2)

if __name__ == '__main__':
    main()

