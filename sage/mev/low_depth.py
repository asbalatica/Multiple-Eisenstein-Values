"""Low-depth rational identities beyond Sage's built-in multizeta tables.

Use the shuffle and stuffle equations to choose a projection onto a single
odd letter. The two-cut test on the kernel of the four cuts is independent
of the choice at depth three. Only a full-rank minor is accepted.
"""
from functools import cache
from hashlib import sha256
from pathlib import Path
import gzip
import json
from math import factorial

from sage.all import QQ, matrix, vector, bernoulli

from .algebra import E, xi, ComparisonRequired
from ._kernels.common import shuffle, compositions
from ._kernels.third import top_cuts
from ._kernels.equations import bits, canon, regular, stuffle, words
from .linear import Echelon, add, combine


@cache
def _cuts_fingerprint():
    path = Path(__file__).resolve().parent/"data"/"cuts18.json.gz"
    if path.exists():
        return sha256(gzip.decompress(path.read_bytes())).hexdigest()


@cache
def _section(n):
    """Load only sections computed with this Sage basis and lower cuts."""
    if n<19:
        return None
    path = Path(__file__).resolve().parent/"data"/("section-%02d.json.gz"%n)
    if not path.exists():
        return None
    from .reduction import _decode
    from sage.modular.multiple_zeta import B_data
    with gzip.open(path) as fd:
        data = json.load(fd)
    if (data["basis"]!=[[list(map(int,v)) for v in r] for r in B_data[:18]]
            or data["cuts"]!=_cuts_fingerprint()):
        return None
    def decode(k):
        return {tuple(u):_decode(row) for u,row in data[k]}
    return (decode("inverse"),decode("correction"),
            {tuple(v):QQ(c) for v,c in data["projection"]},
            {tuple(v):{tuple(q):QQ(c) for q,c in row} for v,row in data["phi"]})


def _pairs(n):
    return tuple((a,n-a) for a in range(3,n-2,2))


@cache
def _relations(n, depth):
    """Rows for a convergent basis up to depth, with product right-hand sides."""
    rows = []
    for i in range(1,n//2+1):
        for a in words(i,depth-1):
            if a[-1]==1 and i>1:
                continue
            for b in words(n-i,depth-len(a)):
                if b[-1]==1 or (i*2 == n and a>b):
                    continue
                row = {}
                for u,c in stuffle(a,b).items():
                    add(row,regular(bits(u)),c)
                rows.append((row,a,b))
                if i>1:
                    row = {}
                    for u,c in shuffle(bits(a),bits(b)).items():
                        add(row,regular(u),c)
                    rows.append((row,a,b))
    return rows


@cache
def _odd_projection(n):
    """Projection of a depth <=3 word onto a single odd generator."""
    if n%2!=1 or n<3:
        raise ValueError("expected an odd weight at least three")
    if (tab:=_section(n)) is not None:
        return tab[2]
    indices = sorted({canon(v) for v in words(n,3) if v[-1]>1})
    sys = Echelon()
    rhs = []
    for row,c in [({(n,):1},1)]+[(x,0) for x,_,_ in _relations(n,3)]:
        ok, co = sys.insert(row,len(rhs))
        if ok:
            rhs.append(QQ(c))
        elif c!=sum(rhs[i]*v for i,v in co.items()):
            raise ArithmeticError("inconsistent linearized double shuffle")
    # Complete to a basis. This fixes the otherwise arbitrary primitive
    # components in length three. It leaves the value on C2 unchanged.
    for v in indices:
        if sys.insert({v:1},len(rhs))[0]:
            rhs.append(QQ(0))
    return {v: sum(rhs[i]*a for i,a in sys.clear({v:1})[1].items()) for v in indices}


@cache
def _projection(w):
    r = regular(w)
    if not r:
        return QQ.zero()
    h = _odd_projection(len(w))
    return sum((a*h[v] for v,a in r.items()), QQ.zero())


@cache
def _two_cuts(w,a):
    value = QQ.zero()
    ends = "0"+w+"1"
    for j in range(len(w)-a+1):
        left,right = ends[j],ends[j+a+1]
        if left==right:
            continue
        cut, rest = w[j:j+a],w[:j]+w[j+a:]
        if "1" not in cut or "1" not in rest:
            continue
        if left=="1":
            cut = cut[::-1]
        value += (-1)**int(left)*_projection(cut)*_projection(rest)
    return value


def _two(v):
    w = bits(v)
    if len(v)==2:
        return {q:QQ(c) for q in _pairs(sum(v)) if (c:=top_cuts(w,q))}
    return {q:c for q in _pairs(sum(v)) if (c:=_two_cuts(w,q[0]))}


def _odd_words(n, r):
    return tuple(tuple(k-1 for k in u) for u in compositions(n+r,r))


@cache
def _three(v):
    """Three cuts on a triple or a depth-five lift with five cuts removed."""
    w = bits(v)
    n = sum(v)
    triples = _odd_words(n,3)
    if len(v)==3:
        return {q:QQ(c) for q in triples if (c:=top_cuts(w,q))}
    out = {}
    ends = '0'+w+'1'
    for a in range(3,n-5,2):
        for j in range(len(w)-a+1):
            left,right = ends[j],ends[j+a+1]
            if left==right:
                continue
            cut,rest = w[j:j+a],w[:j]+w[j+a:]
            if '1' not in cut or rest.count('1')<2:
                continue
            x = _projection(cut[::-1] if left=="1" else cut)*(-1)**int(left)
            if x:
                for b,c in _pairs(n-a):
                    add(out,{(a,b,c):_two_cuts(rest,b)},x)
    return out


@cache
def _triple_lower(v):
    """Single-letter terms of a triple in the chosen normalized section."""
    from .zetas import _zeta
    n = sum(v)
    w = bits(v)
    ends = '0'+w+'1'
    out = {}
    add(out,{(n,):_odd_projection(n)[canon(v)]})
    for a in range(3,n,2):
        for j in range(len(w)-a+1):
            left,right = ends[j],ends[j+a+1]
            if left==right:
                continue
            cut,rest = w[j:j+a],w[:j]+w[j+a:]
            if '1' not in cut or '1' not in rest:
                continue
            x = _projection(cut[::-1] if left=="1" else cut)*(-1)**int(left)
            if x:
                c = sum(d*_zeta(u).get((),0) for u,d in regular(rest).items())
                add(out,{(a,):c*x})
    return out


def _four(v):
    n = sum(v)
    w = bits(v)
    out = {}
    for r in compositions(n+4,4):
        q = tuple(i-1 for i in r)
        c = top_cuts(w,q)
        if c:
            out[q] = QQ(c)
    return out


def _norm(n):
    return QQ.zero() if n%2 else abs(bernoulli(n))/(2*factorial(n))


@cache
def _basis2(n):
    """Triples (normalized expression, two-cut row, ordinary double index)."""
    piv, rows = Echelon(),[]
    for a,b in _pairs(n):
        if a>b:
            continue
        y = {u:QQ(c) for u,c in shuffle((a,),(b,)).items()}
        if piv.insert(y,len(piv))[0]:
            rows.append((xi(a)*xi(b),y,None))
    for v in sorted(((a,n-a) for a in range(1,n-1)),key=lambda u:(u[0]%2==0,u[0]==1,u)):
        y = _two(v)
        if piv.insert(y,len(piv))[0]:
            rows.append((xi(v),y,v))
    return tuple(rows)


@cache
def _rational_parts(n):
    """Fix the even Tate parts of the chosen independent double zetas to zero."""
    if (tab:=_section(n)) is not None:
        return tab[2]
    indices = sorted({canon((a,n-a)) for a in range(1,n-1)})
    cols = {(n,):0, **{v:i+1 for i,v in enumerate(indices) if v!=(n,)}}
    cols = {v:i for i,v in enumerate(cols)}
    A,rhs = [],[]
    def put(row,b):
        A.append([QQ(row.get(v,0)) for v in cols])
        rhs.append(b)
    put({(n,):1},_norm(n))
    for x,y,v in _basis2(n):
        if v:
            put({canon(v):1},0)
    for row,a,b in _relations(n,2):
        put(row,_norm(a[0])*_norm(b[0]))
    B = matrix(QQ,A)
    if B.rank()!=len(cols):
        raise ArithmeticError("the double-shuffle system did not close")
    sol = B.solve_right(vector(QQ,rhs))
    assert B*sol == vector(QQ,rhs)
    return {v:sol[j] for v,j in cols.items()}


def _four_indices(n):
    # Prioritize small even arguments. This normally detects the missing
    # classes before a large search. The final loop is exhaustive.
    seen=set()
    for a in range(2,n-4):
        v=(a,n-a-4,2,2)
        if v[1]>0:
            seen.add(v)
            yield v
    for u in words(n,4):
        if len(u)==4 and u[-1]>1 and u not in seen:
            yield u


def _five_indices(n):
    for a in range(1,n-7):
        for b in range(1,n-a-5):
            yield a,b,n-a-b-4,2,2
    for v in words(n,5):
        if len(v)==5 and v[-1]>1 and v[-2:]!=(2,2):
            yield v


@cache
def triple_section(n):
    """Construct lifts of all ordered triples, in increasing motivic weight.

    Take products first. Supplement ordinary triples by depth-five
    combinations in the kernel of all five-fold cuts. Their three-fold
    cuts then have no ambiguity. Independent new lifts fix their remaining
    single-zeta parts by convention. Only these combinations, never their
    individual summands, are assigned the resulting coordinates.
    """
    from .zetas import inverse_word
    from .algebra import fword
    if (tab:=_section(n)) is not None:
        return tab[:2]
    triples = _odd_words(n,3)
    P,H = Echelon(),Echelon()
    vals,quints,replacements = [],[],{}
    for a,b,c in triples:
        if P.insert(shuffle((a,),(b,c)),len(P))[0]:
            vals.append(xi(a)*inverse_word((b,c)))
    for v in triples:
        if P.insert(_three(v),len(P))[0]:
            vals.append(xi(v)-E.sum(c*xi(a) for a,c in _triple_lower(v).items()))
    top = _odd_words(n,5)
    for v in _five_indices(n):
        if len(P)==len(triples):
            break
        w = bits(v)
        high = {q:QQ(c) for q in top if (c:=top_cuts(w,q))}
        ok,a = H.insert(high,len(H))
        if ok:
            quints.append(v)
            continue
        low = _three(v).copy()
        for i,c in a.items():
            add(low,_three(quints[i]),-c)
        if P.insert(low,len(P))[0]:
            shift = E.sum(c*xi(quints[i]) for i,c in a.items())
            vals.append(xi(v)-shift)
            replacements[v] = shift+E.sum(c*fword(q) for q,c in low.items())
    if len(P)!=len(triples):
        raise ComparisonRequired(f"three-letter lifts have rank {len(P)} of {len(triples)}")
    return {q:combine(vals,P.clear({q:1})[1]) for q in triples},replacements


@cache
def pair_section(n):
    """A rational section of the complete ordered two-letter symbol.

    Depth-four corrections are used only after projecting to the kernel of
    the four-letter symbol. This choice fixes representatives at weights
    beyond the built-in Sage table, with lower Tate terms left in the lifts.
    """
    from .algebra import fword
    if (tab:=_section(n)) is not None:
        return tab[:2]
    pairs = _pairs(n)
    P, H = Echelon(), Echelon()
    vals, quad, known = [], [], {}
    for x,y,v in _basis2(n):
        assert P.insert(y,len(P))[0]
        vals.append(x)
    for v in _four_indices(n):
        if len(P)==len(pairs):
            break
        high = _four(v)
        ok,a = H.insert(high,len(H))
        if ok:
            quad.append(v)
            continue
        low = _two(v).copy()
        for i,c in a.items():
            add(low,_two(quad[i]),-c)
        if not P.insert(low,len(P))[0]:
            continue
        shift = E.sum(c*xi(quad[i]) for i,c in a.items())
        vals.append(xi(v)-shift)
        known[v] = shift+E.sum(c*fword(q) for q,c in low.items())
    if len(P)!=len(pairs):
        raise ComparisonRequired(f"two-letter section has rank {len(P)} of {len(pairs)}")
    return {p:combine(vals,P.clear({p:1})[1]) for p in pairs},known


@cache
def _odd_double(n):
    """Euler's parity reduction by linear equations."""
    keys = [(n,)]+[(a,n-a) for a in range(1,n-1)]
    keys = list(dict.fromkeys(canon(u) for u in keys))
    cols = {u:i for i,u in enumerate(keys)}
    A, b = [],[]
    def put(row,rhs):
        A.append([row.get(u,0) for u in keys])
        b.append(rhs)
    put({(n,):1},{(n,):QQ.one()})
    for row,u,v in _relations(n,2):
        a,c = sorted((u[0],v[0]),key=lambda k:k%2)
        put(row,{(c,):_norm(a)} if c>1 else {})
    odd = [(i,) for i in range(3,n+1,2)]
    B = matrix(QQ,A)
    rhs = matrix(QQ,[[r.get(q,0) for q in odd] for r in b])
    if B.rank()!=len(keys):
        raise ArithmeticError("parity system did not close")
    sol = B.solve_right(rhs)
    assert B*sol==rhs
    return {v:{odd[j]:c for j,c in sol.row(i).dict().items()} for v,i in cols.items()}


def extended_phi(v):
    n = sum(v)
    if (tab:=_section(n)) is not None and v in tab[3]:
        return tab[3][v]
    if len(v)==2:
        if n%2:
            return _odd_double(n)[canon(v)]
        y = _two(v)
        c = _rational_parts(n)[canon(v)]
        if c:
            y[()] = c
        return y
    if len(v)==3 and n%2:
        return {**_three(v),**_triple_lower(v)}
    raise ComparisonRequired(f"this multiple zeta index needs additional reduction data: {v}")
