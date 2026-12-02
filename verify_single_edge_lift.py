"""Verify exact single-edge thresholds for subset sizes 4 through 12.

Run with standard Python 3 and single-edge-lift-certificates.json. The
finite constraints, orbit counts, and every positivity test are exact.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations as C,combinations_with_replacement as CR,permutations,product
from math import comb,perm,gcd
from pathlib import Path
import json,sys

BASE=Path(__file__).resolve().parent
def choose(n,k):return comb(n,k) if 0<=k<=n else 0
def falling(n,k):return perm(n,k) if 0<=k<=n else 0
AUT={3:((0,1,2),(0,2,1)),4:tuple(p for p in permutations(range(4)) if set(p[:2]) in ({0,1},{2,3}))}
@lru_cache(maxsize=None)
def flag(e,f):
    a=set(e)&set(f)
    if a:return (next(iter(a)),*sorted(set(e)^set(f)))
    return tuple(x for pair in sorted((e,f)) for x in pair)

@lru_cache(maxsize=None)
def ordered(a,b,raw):
    return min((a,b,*(u.index(raw[j]) if raw[j]<a else a for j in v)) for u in AUT[a] for v in AUT[b])
def key(p,q):
    a,b=len(p),len(q)
    return min(ordered(a,b,tuple(p.index(i) if i in p else a for i in q)),
               ordered(b,a,tuple(q.index(i) if i in q else b for i in p)))

def quartic_types(types):
    id_of={s:i for i,s in enumerate(types)};rows=set();cases=0
    for ms in CR(C(range(8),2),4):
        arr=set(permutations(ms))
        both=Counter();pairs=set()
        for e,f,g,h in arr:
            both[tuple(sorted((len(set(e)|set(f)),len(set(g)|set(h)))))]+=1
            if e!=f and g!=h:pairs.add((flag(e,f),flag(g,h)))
        H=Counter(id_of[key(p,q)] for p,q in pairs)
        u=len(set(x for e in ms for x in e))
        rows.add((u,len(arr),tuple(sorted(both.items())),tuple(sorted(H.items()))))
        cases+=1
    assert cases==31465
    return sorted(rows)

def coeff(m,k,h,monomial):
    u,orders,both,_=monomial; n=m+h
    base=sum(z*choose(n-i,k-i)*choose(n-j,k-j) for (i,j),z in both)
    base-=orders*choose(n-2,k-2)*choose(n-u,k-u)
    return F(base*comb(m,k)*falling(n,u),comb(n,k)*falling(m,u))

def rule(p):
    return min(tuple(p[i] for i in a) for a in AUT[len(p)])
def orbit_size(row,m):
    d=row.count(4)
    sym=sum(tuple(row[i] for i in a)==row for a in AUT[len(row)])
    n,rem=divmod(falling(m-4,d),sym)
    assert rem==0
    return n

def compressed_counts(types):
    id_of={t:i for i,t in enumerate(types)}
    rows=[]
    for length in (3,4):
        for p in product(range(5),repeat=length):
            if any(p.count(i)>1 for i in range(4)):continue
            if p==rule(p):rows.append(p)
    assert len(rows)==71
    out=[]
    for i,pat in enumerate(rows):
        r=iter(range(4,8))
        p=tuple(next(r) if x==4 else x for x in pat)
        reserved=tuple(x for x in p if x>=4)
        for j,col in enumerate(rows[i:],start=i):
            slots=[t for t,x in enumerate(col) if x==4]
            sym=sum(tuple(col[b] for b in a)==col for a in AUT[len(col)])
            outcome=Counter()
            # Each external position in q either names one distinguished
            # external vertex of p, or takes a fresh value. Each injection of
            # the fresh values is counted by a falling factorial.
            for opt in product((*reserved,None),repeat=len(slots)):
                used=[v for v in opt if v is not None]
                if len(set(used))<len(used):continue
                q=list(col)
                for idx,t in zip(slots,opt):q[idx]=8+idx if t is None else t
                outcome[id_of[key(p,tuple(q))],len(opt)-len(used)]+=1
            out.append((i,j,len(reserved),sym,outcome))
    return rows,out

def compressed(m,raw,types):
    rows,struct=raw
    sizes=[orbit_size(row,m) for row in rows]
    D=len(rows);orbit_counts=[]
    for i,j,a,sym,out in struct:
        hist=Counter()
        for (t,r),v in out.items():hist[t]+=v*falling(m-4-a,r)
        div={t:divmod(x,sym) for t,x in hist.items()}
        assert all(rem==0 for x,rem in div.values())
        vals={t:x for t,(x,_) in div.items() if x}
        assert sum(vals.values())==sizes[j]
        orbit_counts.append((i,j,[(t,x*sizes[i]) for t,x in vals.items()]))
    return D,orbit_counts

def check_orbits_at_nine(raw,types):
    # Direct enumeration independently confirms the pattern counting routine.
    edges=list(C(range(9),2));orbits=defaultdict(list)
    for e,f in C(edges,2):
        p=flag(e,f);orbits[rule(tuple(min(x,4) for x in p))].append(p)
    rows,struct=raw;D,compiled=compressed(9,raw,types)
    for i,j,col in compiled:
        I,J=orbits[rows[i]],orbits[rows[j]]
        obs=Counter(types.index(key(I[0],q)) for q in J)
        assert dict(col)=={t:x*len(I) for t,x in obs.items()}

def sylvester(a):
    # Remove one common scalar, preserving the sign of every leading minor.
    common=0
    for row in a:
        for u in row:common=gcd(common,u)
    assert common>0
    if common>1:a=[[x//common for x in row] for row in a]
    previous=1
    for k,row in enumerate(a):
        p=row[k];assert p>0,(k,p)
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                val,rem=divmod(a[i][j]*p-a[i][k]*a[k][j],previous)
                assert rem==0
                a[i][j]=a[j][i]=val
        previous=p

def verify_case(case,rows,raw,types):
    k,m=case['k'],case['threshold'];assert m>=2*k and k>=3
    D,orbit=compressed(m,raw,types)
    assert [g['r'] for g in case['newton_gram']]==list(range(k-1))
    evals=[[coeff(m,k,h,row) for h in range(k-1)] for row in rows]
    for v in case['newton_gram']:
        r=v['r']; den=int(v['denominator']);vec=list(map(int,v['numerators']))
        assert den>0 and len(vec)==len(types)
        for row,vals in zip(rows,evals):
            target=sum((-1)**(r-h)*comb(r,h)*vals[h] for h in range(r+1))
            actual=sum(num*vec[t] for t,num in row[-1])
            assert actual==target*den,(m,k,r,row,target,actual)
        mat=[[0]*D for _ in range(D)]
        for i,j,col in orbit:mat[i][j]=mat[j][i]=sum(cnt*vec[t] for t,cnt in col)
        sylvester(mat)
    lower=case['strict_lower_witnesses']
    assert [a[0] for a in lower]==list(range(k+1,m))
    for n,a,within,across,outside in lower:
        assert 0<=a<=n
        Y=Z=0
        for j in range(max(0,k-(n-a)),min(k,a)+1):
            z=choose(j,2)*within+j*(k-j)*across+choose(k-j,2)*outside
            num=comb(a,j)*comb(n-a,k-j)
            Y+=num*z**2;Z+=num*z**4
        assert comb(n-2,k-2)*Z>Y*Y
    print(f'k={k} threshold={m} rational Gram matrices={k-1} positive leading minors={(k-1)*71} strict lower witnesses={len(lower)}',flush=True)

def main():
    data=json.loads((BASE/'single-edge-lift-certificates.json').read_text(encoding='utf-8'))
    types=[tuple(t) for t in data['gram_types']]
    assert len(set(types))==28 and len(types)==28
    rows=quartic_types(types);raw=compressed_counts(types);check_orbits_at_nine(raw,types)
    print(f'Checked 31465 monomial representatives on eight labels, {len(rows)} coefficient types, and all orbit counts against direct enumeration at nine vertices.',flush=True)
    cases=data['cases'];assert [c['k'] for c in cases]==list(range(4,13))
    selected=set(map(int,sys.argv[1:])) if len(sys.argv)>1 else {c['k'] for c in cases}
    for c in cases:
        if c['k'] in selected:verify_case(c,rows,raw,types)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('This verifier requires assertions')
    main()

