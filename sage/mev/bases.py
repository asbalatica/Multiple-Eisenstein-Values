"""Compatible bases of explicit spaces, product spaces and top symbols."""
from collections import Counter
from functools import cache
from itertools import product
from math import prod

from sage.all import QQ, matrix

from .algebra import (E, MEV, xi, fword, L, ComparisonRequired, modular_indices,
                      weight)
from .linear import Echelon, add, correct_word
from ._kernels.common import compositions, gamma, dims
from ._kernels import third
from .dimensions import profile, _planes, cusp_count
from .reduction import double_data
from .zetas import inverse_word, SAGE_MAX_WEIGHT


def ordered(w, r):
    """Odd f-words of exact assigned cost w and length r."""
    for ks in compositions(w, r):
        yield tuple(k-1 for k in ks)


def all_ones(a):
    return MEV(tuple((i+1, 1) for i in a))


@cache
def depth_matrix(w, r):
    """Top binary cuts on all-odd convergent indices at cost w."""
    a = list(ordered(w, r))
    bits = ["".join("1"+"0"*(n-1) for n in v) for v in a]
    mat = matrix(QQ, len(a), len(a),lambda i, j: third.top_cuts(bits[i], a[j]))
    mat.set_immutable()
    return mat


@cache
def triple_constraints(w):
    """Equations on the ordered F coordinates of Z_{w,3}.

    Eliminate the corrected B rows, carrying their deleted all-one entries.
    A row of the left kernel reads the remaining relation on the Tate triples.
    """
    piv = {}
    constraints = []
    for lab, z in third.aa_list(w):
        x = {k: QQ(v) for k, v in z.items() if v}
        c = {}
        for u, v in third.corner(*lab).items():
            a = tuple(k-1 for k, t in u)
            c[a] = QQ(v)*(-1)**((sum(a)-1)//2)/QQ(prod(gamma(k) for k, t in u))
        while x:
            k = next(iter(x))
            a = x[k]
            if k in piv:
                row, rhs = piv[k]
                add(x, row, -a)
                add(c, rhs, -a)
            else:
                piv[k] = ({j: b/a for j, b in x.items()}, {j: b/a for j, b in c.items()})
                break
        if not x and c:
            constraints.append(c)
    keys = sorted({k for row in constraints for k in row}, key=lambda k:(sum(k),k))
    A = matrix(QQ, len(constraints), len(keys),
               [row.get(a, 0) for row in constraints for a in keys])
    if A.rank() != _planes(w)[3]:
        raise ArithmeticError("the rank of the triple constraints disagrees with K^0-K")
    A.set_immutable()
    return tuple(keys), A


def _triple_vectors(w):
    keys, A = triple_constraints(w)
    support = set(keys)
    for v in range(12, w+1, 2):
        for q in ordered(v, 3):
            if q not in support:
                yield {q: QQ.one()}
    for row in A.right_kernel().basis_matrix().rows():
        yield {keys[i]: c for i, c in row.dict().items() if c}


def _corner_rows(w,r):
    """Maximal-cost tests from an ordered pair of plane directions.

    In the all-Y corner both contractions vanish. Place the resulting
    three-letter Lie tensor in every position among the remaining letters.
    See the argument and the independent rank check in the reference manual.
    """
    if r<3 or w<4*r+6 or w%2:
        return
    for v in range(18,w-4*(r-3)+1,2):
        for d in range(12,v-5,2):
            a = v-d-2
            for t in range(dims(d)):
                block = {tuple(k-1 for k,b in u):QQ(c)/QQ(prod(gamma(k) for k,b in u))
                         for u,c in third.corner(d,0,a-2,t).items() if c}
                if not block:
                    continue
                for rest in ordered(w-v,r-3):
                    for i in range(r-2):
                        yield {rest[:i]+q+rest[i:]:c for q,c in block.items()}


@cache
def corner_constraints(w,r):
    """Return ordered odd-word labels and a rational matrix of obstructions.

    The rows are necessary conditions on the top pure Tate component at
    weight w and length r in Z(w,r). No sufficiency in general is assumed.
    """
    labels = tuple(ordered(w,r)) if r>=0 and w%2==0 and w>=4*r else ()
    ids = {a:i for i,a in enumerate(labels)}
    data = list(_corner_rows(w,r))
    A = matrix(QQ,len(data),len(labels),{(i,ids[q]):c for i,row in enumerate(data)
                                         for q,c in row.items()},sparse=True)
    A.set_immutable()
    return labels,A


@cache
def corner_rank(w,r):
    """Rank in exact weight w, using sparse elimination."""
    if r==3:
        return cusp_count(w-4)
    elim = Echelon()
    for row in _corner_rows(w,r):
        elim.insert(row,len(elim))
    return len(elim)


def _f_value(a, formal):
    if len(a) == 0:
        return E.one()
    if len(a) == 1:
        return xi(a[0])
    if formal or (sum(a) > SAGE_MAX_WEIGHT and len(a)>3 and len(set(a)) > 1):
        return fword(a)
    return inverse_word(a)


def _multisets(pool, w, r, start=0):
    """Yield the word, used weight, length and coradical degree."""
    yield E.one(), 0, 0, 0
    for i in range(start, len(pool)):
        v, l, x = pool[i]
        if v > w:
            break
        if l <= r:
            for y, a, b, c in _multisets(pool, w-v, r-l, i):
                yield x*y, a+v, b+l, c+1


def _modular(w):
    return [(v, 2, L(*lab)) for v in range(14, w+1, 2) for lab in modular_indices(v)]


def _complementary(w):
    if w < 14:
        return []
    ans = []
    for u in double_data(w)[0]:
        if len(u) != 2 or weight(u) > w:
            continue
        (k,s), (l,t) = u
        if (s,t) != (1,1) and not (s+t) % 2:
            ans.append((k+l, 2, correct_word(u)))
    return ans


def product_basis(kind, w, r, *, quotient=False, formal=False, unrestricted=False):
    """Yield (value, weight cost, length cost, coradical degree)."""
    if min(w,r) < 0 or (quotient and (w % 2 or 4*r > w)):
        return
    w = w//2*2
    r = min(r, w//4)
    if kind == "S":
        pool = [(v,1,xi(v-1)) for v in range(4,w+1,2)]+_modular(w)
        pool.sort(key=lambda a:a[:2])
        for x, v, l, c in _multisets(pool,w,r):
            if not quotient or (v,l)==(w,r):
                yield x, v, l, c
        return
    if kind not in ("P","Z"):
        raise ValueError("expected S, Z, or P")
    if kind == "Z" and not unrestricted:
        # Check the proved range, including the constraints at length three.
        profile("Z", w, r)
        if quotient and r == 3:
            raise ValueError("take the quotient of successive constrained kernels")
    pool = _modular(w)
    if kind == "P":
        pool += _complementary(w)
        pool.sort(key=lambda a:a[:2])
    for x, v, l, c in _multisets(pool,w,r):
        for j in range(r-l+1):
            if kind == "Z" and j == 3 and not unrestricted:
                if quotient:
                    continue
                for z in _triple_vectors(w-v):
                    y = E.sum(a*_f_value(q,formal) for q,a in z.items())
                    yield x*y, v+max(sum(q)+3 for q in z), l+3, c+3
                continue
            for u in range(4*j, w-v+1, 2):
                if quotient and (u+v, j+l) != (w, r):
                    continue
                for q in ordered(u, j):
                    y = all_ones(q) if kind == "P" else _f_value(q,formal)
                    yield x*y, u+v, j+l, c+j


def product_list(kind, w, r, **kw):
    return tuple(row[0] for row in sorted(product_basis(kind,w,r,**kw),
                                         key=lambda z: z[1:]))


def top_basis(w, r, quotient=False):
    if r == 0:
        return (E.one(),) if w >= 0 and (not quotient or w == 0) else ()
    if r < 0 or w < 4*r or (quotient and w % 2):
        return ()
    return tuple(all_ones(a) for u in range(w if quotient else 4*r,w+1,2)
                 for a in ordered(u,r))


def lyndon_basis(w, r, quotient=False):
    if r < 1:
        return ()
    return tuple(all_ones(a) for u in range(w if quotient else 4*r,w+1,2)
                 for a in ordered(u,r) if all(a < a[i:] for i in range(1,r)))
