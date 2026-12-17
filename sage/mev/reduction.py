"""Exact identities, comparison coordinates and translations to explicit values."""
import gzip
import json
from collections.abc import Mapping
from functools import cache, lru_cache
from math import factorial
from pathlib import Path

from sage.all import QQ, bernoulli

from .algebra import (E, MEV, L, xi, fword, element, weight, word, costs,
                      NotInSpace, ComparisonRequired)
from .linear import word_symbol, correct_word, add, times
from ._kernels.common import shuffle
from .zetas import phi_dict, reduce_multizetas, expand_f

_DATA = Path(__file__).resolve().parent/"data"
TABLE_LIMIT = 18
DOUBLE_COMPARISON_LIMIT = 20
PRESENTATION_LIMIT = 20
DOUBLE_TABLE_LIMIT = 44


def _decode(row):
    def atom(tag, u):
        return tag, (word(u) if tag=="E" else tuple(u))
    return E._from_dict({tuple(atom(*b) for b in mon):QQ(c) for mon,c in row})


def _comparison16():
    return _table_at(16)


@cache
def _table_at(w, *, cross=True):
    with gzip.open(_DATA/f"comparison{w}.json.gz") as f:
        rows = json.load(f)
    expr = _decode
    if w < 18:
        return {word(u): expr(row) for u, row in rows}
    # Binary comparison two weights later fixes a direction in the
    # doubles. Check each certificate before eliminating its pivot.
    pivots = []
    for v in range(18, w+int(cross),2):
        with gzip.open(_DATA/f"relations{v+2}.json.gz") as f:
            certificates = list(map(expr,json.load(f)))
        pivot = (("E", ((v-4,v-6),(4,2))),)
        def normalize(x):
            return x/x.monomial_coefficients()[pivot]
        rel = normalize(certificates[0])
        if any(normalize(x).monomial_coefficients()!=rel.monomial_coefficients()
               for x in certificates[1:]):
            raise ArithmeticError("inconsistent cross-weight certificates")
        pivots.append((pivot,rel))
    def eliminate(x):
        for pivot,rel in pivots:
            c = x.monomial_coefficients().get(pivot,0)
            if c:
                x -= c*rel
        return x
    return {word(u): eliminate(expr(row)) for u,row in rows}


@cache
def _endpoint_pivots():
    """Eliminate the terms outside the triple rectangle before pivoting."""
    from .linear import Echelon
    with gzip.open(_DATA/"endpoints20.json.gz") as f:
        rels = [_decode(r) for ks,j,parity,r in json.load(f)]
    high, keep, pivots = Echelon(), [], []
    for z in rels:
        outside = {m:c for m,c in phi_dict(z).items()
                   if costs(m)[0]>20 or costs(m)[1]>3}
        ok, coefficients = high.insert(outside,len(keep))
        if ok:
            keep.append(z)
            continue
        x = z-E.sum(c*keep[i] for i,c in coefficients.items())
        for key,rel in pivots:
            x -= x.monomial_coefficients().get(key,0)*rel
        a = x.monomial_coefficients()
        candidates = [m for m in a if len(m)==1 and m[0][0]=="E"
                      and len(m[0][1])==3 and weight(m[0][1])==20]
        if not candidates:
            if phi_dict(x):
                raise ArithmeticError("unexpected lower endpoint equation")
            continue
        key = max(candidates)
        pivots.append((key,x/a[key]))
    if len(pivots)!=2:
        raise ArithmeticError("unexpected endpoint rank")
    return tuple(pivots)


@cache
def _presented_word(u):
    """Rational expression in a presentation, possibly with redundant labels."""
    if weight(u)==20 and len(u)>2:
        x = _table_at(20)[u]
        for key,rel in _endpoint_pivots():
            c = x.monomial_coefficients().get(key,0)
            if c:
                x -= c*rel
        return x
    return _known(u)


class _DoubleTable(Mapping):
    """Successive double tables with exact shared reflection and shuffle rows."""
    def __init__(self, table, previous):
        self.previous = previous
        self.rows = {word(u):row for u,row in table["rows"]}
        self.shared = {word(u):(word(v),int(s),row)
                       for u,v,s,row in table.get("shared",())}

    def __iter__(self):
        yield from self.previous
        yield from self.rows
        yield from self.shared

    def __len__(self):
        return len(self.previous)+len(self.rows)+len(self.shared)

    @lru_cache(maxsize=512)
    def __getitem__(self, u):
        if u in self.rows:
            return {int(i):QQ(b) for i,b in self.rows[u]}
        if u in self.shared:
            v,s,diff = self.shared[u]
            row = {i:s*c for i,c in self[v].items()}
            add(row,{int(i):QQ(b) for i,b in diff})
            return row
        return self.previous[u]

    __hash__ = object.__hash__
    __eq__ = object.__eq__


@cache
def _doubles(w):
    path = _DATA/("double26.json.gz" if w<=26 else f"double-{w}.json.gz")
    if path.exists():
        with gzip.open(path) as f:
            tab = json.load(f)
        basis = tuple(word(u) for u in tab["basis"])
        rows = {}
        if w>26:
            old, data = _doubles(w-2)
            if old!=basis[:len(old)]:
                raise ArithmeticError("incompatible double basis at weight "+str(w))
            rows = data
        return basis, _DoubleTable(tab,rows)
    from ._kernels.double import all_rows, reduction
    basis, data = reduction(all_rows(w, quiet=True))
    return tuple(map(word, basis)), {word(u): a for u, a in data.items()}


def double_data(w):
    return _doubles(max(26, 2*(w//2)))


def double_basis(w, r=2):
    if min(w,r)<0:
        return ()
    if r==0 or w<4:
        return (E.one(),)
    if r==1:
        return (E.one(),)+tuple(MEV(k,1) for k in range(4,w+1,2))
    return tuple(MEV(u) for u in double_data(w)[0] if weight(u) <= w and len(u) <= r)


@cache
def _pairs():
    """All-one reductions from the b-degree two associator equations."""
    with gzip.open(_DATA/f"pairs{DOUBLE_TABLE_LIMIT}.json.gz") as f:
        return {word(u):_decode(row) for u,row in json.load(f)}


@cache
def _double_lift(u):
    if weight(u)<=DOUBLE_COMPARISON_LIMIT:
        return _known(u)
    if len(u)==1:
        return single(*u[0])
    if all(s==1 for k,s in u) and weight(u)<=DOUBLE_TABLE_LIMIT:
        return _pairs()[u]
    return MEV(u)


def reduce_double(u):
    u = word(u)
    if len(u) > 2:
        raise ValueError("expected at most two slots")
    basis, table = double_data(weight(u))
    return E.sum(c*MEV(basis[i]) for i, c in table[u].items())


def single(k, s):
    if s % 2 == 0:
        return E((-1)**(s//2)*bernoulli(s)*bernoulli(k-s)/(2*s*(k-s)))
    if s == 1 or s == k-1:
        a = QQ((-1)**(k//2-1)*factorial(k-2))/2
        return (a if s == 1 else (-1)**(k//2)*a)*xi(k-1)
    return E.zero()


@cache
def odd_value(u):
    """Odd exchange in the rational triangular modular basis, every weight."""
    from ._kernels import double as d
    (k, s), (l, t) = u
    if (s+t) % 2 != 1:
        raise ValueError("the sum of exponents must be odd")
    result = E.zero()
    for v, c in d.real(d.odd(k,l,s,t), s+t).items():
        if v[0] == "modular":
            result += c*L(*v[1:])
        elif v[0] == "single":
            result += c*single(v[1], 1)
        else:
            raise ArithmeticError("unexpected parity in odd exchange")
    return result


def _substitute(expr, replace):
    out = E.zero()
    for m, c in expr:
        term = E(c)
        for tag, u in m:
            term *= replace(u) if tag == "E" else E._atom(tag, u)
        out += term
    return out


@cache
def _known(u):
    if not u:
        return E.one()
    if len(u) == 1:
        return single(*u[0])
    if weight(u) <= TABLE_LIMIT or (len(u)==2 and weight(u)<=DOUBLE_COMPARISON_LIMIT):
        return _table_at(max(16,weight(u)))[u]
    if len(u) == 2:
        if sum(s for k, s in u) % 2:
            return odd_value(u)
        basis, table = double_data(weight(u))
        return E.sum(c*_double_lift(basis[i]) for i,c in table[u].items())
    # Identical letters give a divided power, including the vanishing singles.
    if len(set(u)) == 1:
        return single(*u[0])**len(u)/factorial(len(u))
    if weight(u)==20:
        x = _presented_word(u)
        if not any(t=="E" and len(v)>2 and weight(v)==20
                   for m,c in x for t,v in m):
            return x
        raise ComparisonRequired("the weight-20 triple comparison has unresolved columns")
    if all(s == 1 for k, s in u):
        return MEV(u)
    if all(s == k-1 for k, s in u):
        return (-1)**(weight(u)//2)*_known(tuple((k, 1) for k, s in u[::-1]))
    raise ComparisonRequired(f"a comparison row is required for {u}")


def explicit(x):
    """Remove all Eisenstein generators or report a remaining component."""
    x = element(x)
    try:
        y = _substitute(x, _presented_word)
    except ComparisonRequired:
        y = None
    # Preserve the actual lift for the single-valued operation whenever possible.
    if y is not None and not any(m and m[0][0]=="E" for m,c in y):
        return y
    row = ambient(x)
    for m in row:
        for tag,u in m:
            if tag=="T" or (tag=="B" and (len(u)>2 or weight(u)>DOUBLE_COMPARISON_LIMIT)):
                raise ComparisonRequired("a comparison with multizetas is required for "
                                         +str(MEV(u)))
    for m in row:
        for tag,u in m:
            if tag=="B":
                raise NotInSpace("the complementary cusp coordinate "+str(MEV(u))
                                 +" has nonzero coefficient")
    return E._from_dict(row)


def as_multizeta(x, *, simplify=True):
    z = explicit(x)
    return reduce_multizetas(z) if simplify else expand_f(z)


def simplify(x):
    x = element(x)
    try:
        y = _substitute(x, _presented_word)
        if any(m and m[0][0]=="E" and weight(m[0][1])>PRESENTATION_LIMIT for m,c in y):
            try:
                y = explicit(x)
            except (NotInSpace,ComparisonRequired):
                pass
        return reduce_multizetas(y)
    except ComparisonRequired:
        if x.length() <= 2:
            return _substitute(x, reduce_double)
        return reduce_multizetas(explicit(x))


def ambient_degree(m):
    return sum(len(v) if t in ("F", "T") else len(v)-1 if t=="B" else 1
               for t, v in m)


def _separate(m):
    """Split off the full symbol from each complementary coordinate.

    For unknown all-one doubles keep their independent ordered coordinates.
    The two parameters in the weight-16 comparison are independent modulo
    Z. Their C1 coordinates are defined by subtracting their known symbols.
    """
    if not m or m[0][0] != "E":
        return {m: QQ.one()}
    u = m[0][1]
    limit = PRESENTATION_LIMIT
    if weight(u) > limit and all(s == 1 for k, s in u):
        return {tuple(sorted((("T", u),)+m[1:])): QQ.one()}
    out = {tuple(sorted((("B", u),)+m[1:])): QQ.one()}
    for a, c in word_symbol(u).items():
        y = tuple((i+1, 1) for i in a)
        if weight(y) <= PRESENTATION_LIMIT:
            # The small parameters are given separate, abstract C1 labels B.
            # For high weights use the actual all-one columns to correct.
            if weight(u) <= limit:
                z = fword(a)*E.monomial(m[1:])
                add(out, phi_dict(z), c)
            else:
                z = _known(y)*E.monomial(m[1:])
                add(out, ambient(z), c/word_symbol(y)[a])
        else:
            key = tuple(sorted((("T", y),)+m[1:]))
            add(out, {key: c/word_symbol(y)[a]})
    return out


def presentation(x):
    """Upper presentation. A zero here proves an identity in the comparison."""
    z = _substitute(element(x), _presented_word)
    out = {}
    for m, c in phi_dict(z).items():
        add(out, _separate(m), c)
    return out


@cache
def _all_factors(u):
    """Triangular inverse of shuffle, indexed by tuples of Lyndon words."""
    from .products import _factors
    parts = tuple(_factors(u))
    if len(parts)<=1:
        return {parts: QQ.one()}
    a,b = u[:-len(parts[-1])],parts[-1]
    product = shuffle(a,b)
    out = {tuple(sorted(factors+(b,))):c for factors,c in _all_factors(a).items()}
    for v,c in product.items():
        if v!=u:
            add(out,_all_factors(v),-c)
    return times(out,QQ.one()/product[u])


def _multiply(a,b):
    """Multiply period coordinates. Only the F words use shuffle."""
    out = {}
    for m,c in a.items():
        u = next((v for t,v in m if t=="F"),())
        for n,d in b.items():
            v = next((w for t,w in n if t=="F"),())
            rest = tuple(p for p in m+n if p[0]!="F")
            for s,h in shuffle(u,v).items():
                key = tuple(sorted(rest+((("F",s),) if s else ())))
                add(out,{key:c*d*h})
    return out


@cache
def _ordered_row(u):
    """Keep only unresolved Lyndon factors as separate ordered coordinates."""
    if not u:
        return {():QQ.one()}
    if len(u)==1 or weight(u)<=PRESENTATION_LIMIT:
        return presentation(MEV(u))
    if len(u)==2 and weight(u)<=DOUBLE_TABLE_LIMIT:
        return {tuple(sorted(("T" if t=="E" else t,v) for t,v in m)):c
                for m,c in phi_dict(_pairs()[u]).items()}
    out = {}
    for factors,c in _all_factors(u).items():
        val = {():c}
        for v in factors:
            a = {(("T",v),):QQ.one()} if v==u else _ordered_row(v)
            val = _multiply(val,a)
        add(out,val)
    return out


def _straighten(row):
    if not any(t=="T" for m in row for t,u in m):
        return row
    out = {}
    for m,c in row.items():
        a = {tuple(v for v in m if v[0]!="T"):c}
        for tag,u in m:
            if tag=="T":
                a = _multiply(a,_ordered_row(u))
        add(out,a)
    return out


def _product_coordinates(x):
    """Reassemble products whose individual shuffled words exceed the tables."""
    from .products import product_model
    out = {}
    for m,c in product_model(x).items():
        v = {():c}
        for tag,u in m:
            if tag=="A":
                a = _ordered_row(u)
            elif tag=="B" and weight(u)<=DOUBLE_COMPARISON_LIMIT:
                a = presentation(correct_word(u))
            else:
                a = {((tag,u),):QQ.one()}
            v = _multiply(v,a)
        add(out,v)
    return out


@cache
def _basis20():
    from .spaces import calM
    return calM(20,5)._linear()


def leading_row(row):
    """Common symbol of the highest terms, including any ordered MEV factors."""
    degree = max(map(ambient_degree,row),default=-1)
    out = {}
    for m,b in row.items():
        if ambient_degree(m)!=degree:
            continue
        term = {tuple(p for p in m if p[0]!="T"):b}
        for tag,u in m:
            if tag=="T":
                term = _multiply(term,{(("F",a),):c for a,c in word_symbol(u).items()})
        add(out,term)
    return out


def ambient(x):
    """Return QQ coordinates only when their independence is known."""
    try:
        row = _straighten(presentation(x))
    except ComparisonRequired:
        row = _product_coordinates(x)
    if any(t=="B" and len(u)>2 and weight(u)==20 for m in row for t,u in m):
        # The selected basis is independent by its symbols and the
        # parabolic/inner minor. A reduction to it certifies this input.
        v = _basis20()
        rest, _ = v.reducer.clear(row)
        if rest:
            raise ComparisonRequired("the weight-20 presentation is an upper bound. "
                                     "An additional comparison is needed for this expression.")
    if any(tag=="T" for m in row for tag,u in m) and not leading_row(row):
        raise ComparisonRequired("the ordered symbol cancels against explicit periods. "
                                 "A lower comparison is required.")
    return row


def filtration(x):
    """Coradical degree of the specified lift, including cancellations (-1 for zero)."""
    return max(map(ambient_degree, ambient(x)), default=-1)
