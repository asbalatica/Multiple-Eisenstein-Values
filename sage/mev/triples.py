"""Choose actual triple combinations by the two-slot maps of Section 18."""
from collections import Counter, defaultdict
from functools import cache
from math import prod

from sage.all import QQ, matrix
from ._kernels import third as th
from ._kernels.common import lam, dims
from .linear import add, Echelon, correct_word, word_symbol
from .dimensions import triple_ranks
from .algebra import E, weight


def _lift(z, p):
    """Apply an equivariant map given at Y^m to a full period polynomial."""
    m = len(p)-1
    v = {u: QQ(c) for u,c in z.items()}
    out = {}
    for j in range(m,-1,-1):
        if p[j]:
            add(out,v,QQ(p[j]))
        if not j:
            break
        # Apply X d/dY, divided by j, on each tensor component.
        nxt = {}
        for u,c in v.items():
            for i,(d,t) in enumerate(u):
                if t:
                    x = u[:i]+((d,t-1),)+u[i+1:]
                    nxt[x] = nxt.get(x,0)+c*t/j
        v = {u:c for u,c in nxt.items() if c}
    return out


def _parabolic(w,b,parity):
    """Return direct, omitted and Tate rows in rational Hecke coordinates."""
    s = dims(b)
    p = [th.period(b,parity,i) for i in range(s)]
    X,Y,T = th.parab(w,b)
    # X admits every pair of source and target embeddings.
    for lab,z in X:
        for poly in p:
            yield "J", _lift(z,poly)
    for start in range(0,len(Y),s):
        block = Y[start:start+s]
        for i, (lab,z) in enumerate(block):
            for j,poly in enumerate(p):
                yield "omitted", _lift(z,poly)
        if s == 1:
            continue
        # The ideal (lambda_f-lambda_g) imposes the off-diagonal restriction.
        rows = [[{} for _ in range(s)] for _ in range(s)]
        for i,(_,z) in enumerate(block):
            for j,poly in enumerate(p):
                v = _lift(z,poly)
                for l,c in enumerate(th.power(b,i+1)):
                    add(rows[l][j],v,c)
                for l,c in enumerate(th.power(b,j+1)):
                    add(rows[i][l],v,-c)
        for group in rows:
            for row in group:
                yield "J", row
    # The source and target of a Tate substitution are the same eigenplane.
    for start in range(0,len(T),s):
        rows = [{} for i in range(s)]
        for i,(_,z) in enumerate(T[start:start+s]):
            for j,poly in enumerate(p):
                v = _lift(z,poly)
                for l,c in enumerate(th.power(b,i+j)):
                    add(rows[l],v,c)
        for row in rows:
            yield "T", row


def _real(z):
    out = {}
    for k, c in z.items():
        u = tuple((a,b+1) for a,b in k)
        e = sum(s for a,s in u)
        out[u] = QQ(c)*(-1)**(e//2)/lam(u)
    return out


def _derivatives(w):
    rows = list(th.aa_list(w))
    for lab,z in th.plus_rows(rows):
        yield "plus", _real(th.boundary(z))
    for lab,z in rows:
        yield "inner", _real(th.boundary(z))
    for v in range(18,w+1,2):
        for b in range(12,v,2):
            if dims(b):
                for parity in (0,1):
                    for tag,z in _parabolic(v,b,parity):
                        yield tag,_real(z)


@cache
def _data(w):
    """Rows of the correction acting on actual triple coordinates.

    Omitted scalar rows are retained as auxiliary constraints when taking
    duals. This makes the selected columns independent of the unknown
    scalars in (18.10), whenever the verified separation test succeeds.
    """
    w = (w//2)*2
    data = defaultdict(list)
    support = set()
    for tag, row in _derivatives(w):
        support.update(row)
        data[tag].append(row)
    # Evaluate on Lambda(u) corrected by its full length-three symbol.
    projections = defaultdict(dict)
    for u in sorted(support):
        if all(s == 1 for k,s in u):
            continue
        for a,c in word_symbol(u).items():
            y = tuple((q+1,1) for q in a)
            projections[y][u] = c/word_symbol(y)[a]
    piv = Echelon()
    tags, rows = [], []
    for tag in ("plus","inner","J","omitted","T"):
        for row in data[tag]:
            x = dict(row)
            for u,c in row.items():
                if all(s == 1 for k,s in u):
                    x.pop(u,None)
                    add(x,projections[u],-c)
            if piv.insert(x,len(rows))[0]:
                tags.append(tag)
                rows.append(x)
    d = triple_ranks(w)
    assert tags.count("plus")==d["K_plus"]
    assert tags.count("inner")==d["K"]-d["K_plus"]
    if tags.count("J")+tags.count("T")!=d["parabolic"]:
        raise ArithmeticError(f"failed to separate the parabolic rows at weight {w}")
    cols = list(piv.pivots)
    B = matrix(QQ,len(rows),len(cols),[row.get(k,0) for row in rows for k in cols])
    if not B.is_invertible():
        raise ArithmeticError("dependent columns in triple period matrix")
    B.set_immutable()
    # Restrict the corrected tests to the smaller rectangle. A new test
    # whose restriction is a combination of earlier restrictions supplies
    # a functional on the quotient. For the parabolic tests both terms
    # (including the omitted scalar term) start at the same weight.
    old = Echelon()
    new = []
    for i,(tag,row) in enumerate(zip(tags,rows)):
        if tag=="omitted":
            continue
        if tag in ("J","T"):
            if all(weight(u)==w for u in row):
                new.append(i)
            continue
        if not old.insert({u:c for u,c in row.items() if weight(u)<w},i)[0]:
            new.append(i)
    earlier = triple_ranks(w-2)
    expected = d["K"]+d["parabolic"]-earlier["K"]-earlier["parabolic"]
    if len(new)!=expected:
        raise ArithmeticError("the restricted triple tests have unexpected rank")
    return tuple(tags),tuple(cols),B,tuple(new)


def extra_data(w):
    return _data(w)[:3]


@cache
def extra_basis(w,saturated=False,quotient=False,generators=False):
    """Additional representatives for calM or D over the product subspace."""
    tags, cols, B, new = _data(w)
    if not tags:
        return ()
    corrections = [correct_word(u) for u in cols]
    # In the absence of omitted rows independent pivot columns already work.
    if not saturated and not quotient and not generators and "omitted" not in tags:
        return tuple(corrections)
    inv = B.inverse()
    return tuple(E.sum(c*corrections[j] for j,c in inv.column(i).dict().items())
                 for i,t in enumerate(tags) if (not quotient or i in new)
                 and (not generators or t!="inner")
                 and (t=="inner" if saturated else t!="omitted"))
