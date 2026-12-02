"""Second exact implementation of the fixed and uniform threshold certificates.

Uses polarization, direct enumeration on five small ground sets, and interpolation
of their orbit counts. No imports from the certificate-generating implementation.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, gcd, perm
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def orientations(t):
    if len(t) == 3:
        return [t, (t[0], t[2], t[1])]
    return [(*x, *y) for a, b in ((t[:2], t[2:]), (t[2:], t[:2]))
            for x in (a, a[::-1]) for y in (b, b[::-1])]


@lru_cache(None)
def normalize(t):
    return min(orientations(t))


def flag(e, f):
    common = set(e).intersection(f)
    if common:
        center, = common
        return (center, *sorted(set(e).union(f) - common))
    return tuple(v for edge in sorted((e, f)) for v in edge)


@lru_cache(None)
def anchored(size, marks):
    return min((size, len(marks), *normalize(tuple(p.index(j) if j < size else size for j in marks)))
               for p in orientations(tuple(range(size))))


def type_key(a, b):
    def side(p, q):
        return anchored(len(p), tuple(p.index(v) if v in p else len(p) for v in q))
    return min(side(a, b), side(b, a))


def polarized_rows(types):
    rows = set()
    for a, b, c, d in combinations_with_replacement(combinations(range(8), 2), 4):
        products, unions = [], []
        for e, f, g, h in ((a,b,c,d), (a,c,b,d), (a,d,b,c)):
            unions.append(tuple(sorted((len(set((*e,*f))), len(set((*g,*h)))))))
            if e != f and g != h:
                products.append(types.index(type_key(flag(e,f), flag(g,h))))
        rows.add((len(set((*a,*b,*c,*d))), tuple(sorted(unions)), tuple(sorted(products))))
    return sorted(rows)


def quotient_samples(types):
    # Conditional on p, each entry counts injections of at most four fresh
    # labels. It is a polynomial in the ground-set size of degree at most four.
    tables = []
    for size in range(8, 13):
        groups = defaultdict(list)
        for e,f in combinations(combinations(range(size),2), 2):
            a = flag(e,f)
            groups[normalize(tuple(min(v,4) for v in a))].append(a)
        assert len(groups) == 71
        order = sorted(groups, reverse=True)
        tables.append([Counter(types.index(type_key(groups[i][0], b)) for b in groups[j])
                       for i in order for j in order])
    return tables


def extrapolate(tables, size):
    # Five Lagrange weights at integer size in the basis of point evaluations.
    factors = []
    for j in range(8,13):
        x = Fraction(1)
        for i in range(8,13):
            if i != j:
                x *= Fraction(size-i, j-i)
        assert x.denominator == 1
        factors.append(x.numerator)
    out = []
    for col in zip(*tables):
        entry = Counter()
        for row, weight in zip(col, factors):
            for t,v in row.items():
                entry[t] += weight*v
        assert all(v >= 0 for v in entry.values())
        out.append([(t,v) for t,v in entry.items() if v])
    return out


def positive_quotient(matrix):
    # Each row is a positive multiple of its counterpart in a symmetric
    # matrix (scale initially by the orbit sizes). Eliminate in this basis.
    while matrix:
        first, *tail = matrix
        pivot = first[0]
        assert pivot > 0
        matrix = []
        for row in tail:
            rest = [pivot*b - row[0]*a for a,b in zip(first[1:], row[1:])]
            divisor = gcd(*rest)
            assert divisor > 0
            matrix.append([x//divisor for x in rest])


def choose(n,k):
    return comb(n,k) if 0 <= k <= n else 0


def audit_fixed(data, types, rows):
    tables = quotient_samples(types)
    for case in data['cases']:
        k, m = case['k'], case['threshold']
        quotient = extrapolate(tables, m)
        values = []
        for j in range(k-1):
            n = m+j
            def count(u):
                return choose(n-u, k-u)
            vals = []
            for u, unions, _ in rows:
                base = sum(count(a)*count(b) for a,b in unions) - 3*count(2)*count(u)
                vals.append(Fraction(4*base*comb(m,k)*perm(n,u), comb(n,k)*perm(m,u)))
            values.append(vals)
        for r, gram in enumerate(case['newton_gram']):
            nums = list(map(int, gram['numerators']))
            for c, (_, _, products) in enumerate(rows):
                delta = sum((-1)**(r-i)*comb(r,i)*values[i][c] for i in range(r+1))
                assert sum(nums[t] for t in products) == int(gram['denominator'])*delta
            flat = [sum(nums[t]*v for t,v in entry) for entry in quotient]
            positive_quotient([flat[i:i+71] for i in range(0,len(flat),71)])
        assert [z[0] for z in case['strict_lower_witnesses']] == list(range(k+1,m))
        for n, a, p, q, r in case['strict_lower_witnesses']:
            y2 = y4 = 0
            for j in range(k+1):
                score = choose(j,2)*p+j*(k-j)*q+choose(k-j,2)*r
                mass = choose(a,j)*choose(n-a,k-j)
                y2 += mass*score**2
                y4 += mass*score**4
            assert comb(n-2,k-2)*y4 > y2**2
        print(f'k={k}: all polarized identities, quotient signs and strict witnesses passed', flush=True)


def mobius_templates(types, r):
    labeled = tuple(range(r))
    shapes = set()
    for e,f in combinations(combinations(range(r+4),2),2):
        a = flag(e,f)
        if set(labeled).issubset(a):
            shapes.add(normalize(tuple(v if v < r else 99 for v in a)))
    shapes = sorted(shapes)
    assert len(shapes) == (2,3,5,6,3)[r]
    block = []
    for a in shapes:
        row = []
        for b in shapes:
            terms = []
            for mask in range(2**r):
                p = tuple(v if v < r else i+10 for i,v in enumerate(a))
                q = tuple(v if v < r and mask&(1<<v) else i+20 for i,v in enumerate(b))
                terms.append(((-1)**(r-mask.bit_count()), types.index(type_key(p,q))))
            row.append(terms)
        block.append(row)
    return block


def audit_uniform(data, types, rows):
    from sympy import Matrix
    blocks = [mobius_templates(types, r) for r in range(5)]
    nodes = {(x,y) for x in range(9) for y in range(9-x)}
    mats = {}
    for gram in data['coefficients']:
        x, y = gram['i'], gram['j']
        v = list(map(int, gram['numerators']))
        assert int(gram['denominator']) > 0
        mats[x,y] = [Fraction(a,int(gram['denominator'])) for a in v]
        for block in blocks:
            B = Matrix([[sum(s*v[t] for s,t in cell) for cell in row] for row in block])
            assert B.is_symmetric()
            # A real symmetric matrix has only real eigenvalues. Nonnegative
            # coefficients of det(xI+B) exclude negative eigenvalues.
            poly = (-B).charpoly().all_coeffs()
            assert all(c >= 0 for c in poly)
            if x == y == 0:
                assert poly[-1] > 0
    assert set(mats) == nodes
    # Check identities away from the author's grid as well. The translated
    # grid also determines a polynomial of total degree at most eight.
    for i,j in nodes:
        x, y = 2+i, 3+j
        q = [sum(comb(x,a)*comb(y,b)*v[t] for (a,b),v in mats.items() if a<=x and b<=y)
             for t in range(len(types))]
        k = 8+x
        n = 9*k+y
        rho = [Fraction(choose(n-h,k-h), choose(n-2,k-2)) for h in range(9)]
        d = perm(n-2,6)*perm(n-2,2)
        for u, unions, products in rows:
            assert sum(q[t] for t in products) == 4*d*(sum(rho[a]*rho[b] for a,b in unions)-3*rho[u])
    print('Uniform bound: all 225 symmetric characteristic polynomials and an independent translated grid passed.',flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    fixed = json.loads((ROOT/'single-edge-lift-certificates.json').read_bytes())
    uniform = json.loads((ROOT/'single-edge-linear-wedge.json').read_bytes())
    assert fixed['gram_types'] == uniform['gram_types']
    types = list(map(tuple,fixed['gram_types']))
    rows = polarized_rows(types)
    audit_uniform(uniform, types, rows)
    audit_fixed(fixed, types, rows)
