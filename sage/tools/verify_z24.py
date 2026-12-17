"""Verify the length-four descent and both independent lifts at cost 24.

Run using Sage's Python. No numerical values or precomputed ranks are
inputs. See the explicit-subspace page of the manual for the proof.
"""
from functools import cache
from pathlib import Path
from collections import Counter
from itertools import islice
import random
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, matrix, vector
from mev import Z, QZ, xi, fword, corner_constraints, depth_matrix
from mev._kernels import equations as eq
from mev._kernels.common import shuffle
from mev.bases import ordered
from mev.higher_zeta import (G18, G19, G20, length_four_lift, proper_image)
from mev.linear import Echelon, add
from mev.zetas import phi_dict, _zeta, inverse_word


def obstruction(letter,weight):
    keys,A = corner_constraints(weight,3)
    assert A.rank()==1
    row = {}
    for j,c in A.row(0).dict().items():
        q = keys[j]
        add(row,{(letter,)+q:c})
        add(row,{q+(letter,):-c})
    lead = row[min(row)]
    return {q:c/lead for q,c in row.items()}


@cache
def primitive(w):
    return sum((c*_zeta(u).get((len(w),),0)
                for u,c in eq.regular(w).items()),QQ.zero())


@cache
def cuts(w,k):
    if k==len(w):
        return (('',primitive(w)),)
    ends = '0'+w+'1'
    out = Counter()
    for j in range(len(w)-k+1):
        left,right = ends[j],ends[j+k+1]
        if left==right:
            continue
        u = w[j:j+k]
        c = -primitive(u[::-1]) if left=='1' else primitive(u)
        out[w[:j]+w[j+k:]] += c
    return tuple((v,c) for v,c in out.items() if c)


@cache
def coefficient(w,q):
    if not q:
        return QQ(not w)
    return sum((c*coefficient(v,q[1:]) for v,c in cuts(w,q[0])),QQ.zero())


@cache
def parse(w):
    """Substitute a for the first letter and ba-ab for the second."""
    if not w:
        return (('',1),)
    out = []
    if w[0]=='a':
        out.extend(('0'+v,c) for v,c in parse(w[1:]))
    if len(w)>=2 and w[0]!=w[1]:
        out.extend(('1'+v,c*(1 if w[0]=='b' else -1)) for v,c in parse(w[2:]))
    return tuple(out)


def probes(n):
    rng = random.Random(112)
    while True:
        places = rng.sample(range(n),6)
        w = ''.join(('ba' if rng.randrange(2) else 'ab') if i in places else 'a'
                    for i in range(n))
        yield 'a'+w if rng.randrange(2) else w+'a'


def theta(row):
    @cache
    def evaluate(w):
        return sum(c*coefficient(w,q) for q,c in row.items())

    def K(w):
        return sum((c*evaluate(v) for v,c in parse(w)),QQ.zero())

    def commutator(w):
        return (K(w[1:]) if w[0]=='a' else 0) - (K(w[:-1]) if w[-1]=='a' else 0)
    return evaluate,commutator


def pure(x,n,d):
    return {m[0][1]:c for m,c in phi_dict(x).items()
            if len(m)==1 and m[0][0]=='F' and sum(m[0][1])==n and len(m[0][1])==d}


def test_lower():
    row = obstruction(3,18)
    evaluate,commutator = theta(row)
    for q in ordered(22,4):
        for i in range(1,4):
            assert not sum(row.get(u,0)*c for u,c in shuffle(q[:i],q[i:]).items())
    for d,expected in ((4,560),(5,1820)):
        count = 0
        for v in eq.words(18,d):
            if len(v)==d and v[-1]>=2:
                assert not evaluate(eq.bits(v))
                count += 1
        assert count==expected
    print("Depth 4 and 5 vanish on 560 and 1820 indices")
    V = Z(22,4,formal=True)
    # All the lower pure Tate coordinates on the real side.
    for d in (2,4):
        for w in range(4*d,19+d,2):
            if (w,d)==(22,4):
                continue
            for q in ordered(w,d):
                assert fword(q) in V
    piv = Echelon()
    for x in V.basis()+tuple(xi(3)*y for y in Z(20,3,formal=True).basis()):
        p = pure(x,18,4)
        if p:
            assert not sum(row.get(q,0)*c for q,c in p.items())
            piv.insert(p,len(piv))
    assert len(piv)==19
    a = length_four_lift()
    assert not pure(a,18,6)
    assert evaluate(eq.bits(G18))==sum(c*row.get(q,0) for q,c in pure(a,18,4).items())
    assert evaluate(eq.bits(G18)) and piv.insert(pure(a,18,4),19)[0]
    print("Four-letter rank at zeta weight 18 goes from 19 to 20")
    return commutator


def test_descent(commutator):
    seqs = [s for s in eq._small_group(24,6) if len(s)>4]
    assert Counter(map(len,seqs))=={5:75,6:1}
    rows = []
    for w in islice(probes(18),77):
        assert w.count('a')==19 and w.count('b')==6
        rows.append([eq.Rtop(w,s) for s in seqs]+[commutator(w)])
    A = matrix(QQ,rows)
    target = vector(QQ,[0]*76+[1])
    assert A.rank()==77
    assert A.solve_left(target)*A==target
    print("Real associator comparison has rank 77 with 76 nuisance columns")


def test_generators():
    for n,d,G,r0,r1 in ((20,4,G20,27,33),(19,5,G19,12,15)):
        piv = Echelon()
        keys = tuple(ordered(n+d,d))
        for q in keys:
            for i in range(1,d):
                piv.insert(shuffle(q[:i],q[i:]),len(piv))
        assert len(piv)==r0
        T = depth_matrix(n+d,d)
        for v in G:
            row = {keys[j]:c for j,c in T.row(keys.index(v)).dict().items()}
            assert row=={q:c for q,c in proper_image(v).items() if len(q)==d}
            assert piv.insert(row,len(piv))[0]
        assert len(piv)==r1
        print("Weight",n,"rank modulo shuffles",r1-r0)
    for n,d in ((18,4),(19,5)):
        for q in ordered(n+d,d):
            assert phi_dict(inverse_word(q))=={(('F',q),):1}
    for r,dim,gr in ((4,238,{3:3,4:33}),(5,259,{5:15}),(6,260,{6:1})):
        V = Z(24,r)
        assert V.dimension()==dim and V.matrix(V.basis()).is_one()
        assert QZ(24,r).graded_dimensions()==gr
        assert QZ(24,r).matrix(QZ(24,r).basis()).is_one()
        keys,A = corner_constraints(24,r)
        for x in V.basis():
            p = pure(x,24-r,r)
            assert not A*vector(QQ,[p.get(q,0) for q in keys])
        print("Z(24,%d)"%r,dim,"QZ",gr)


if __name__=="__main__":
    test_descent(test_lower())
    test_generators()
