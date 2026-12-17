"""Reduce arbitrary shuffle products in the cost-filtered product algebra."""
from functools import cache
from math import factorial

from sage.all import QQ
from .algebra import E, element, MEV, weight, ComparisonRequired
from ._kernels.common import shuffle
from .linear import add, word_symbol
from .reduction import single, odd_value, double_data
from .zetas import phi_dict


def _factors(u):
    """Chen--Fox--Lyndon factorization in nonincreasing lexicographic order."""
    i = 0
    while i < len(u):
        j, k = i+1, i
        while j < len(u) and u[k] <= u[j]:
            k = i if u[k] < u[j] else k+1
            j += 1
        d = j-k
        while i <= k:
            yield u[i:i+d]
            i += d


def _mul(a, b):
    """One ordered A word together with a commutative monomial."""
    out = {}
    for x, c in a.items():
        u, y = (x[0][1], x[1:]) if x and x[0][0] == "A" else ((), x)
        for z, d in b.items():
            v, t = (z[0][1], z[1:]) if z and z[0][0] == "A" else ((), z)
            rest = tuple(sorted(y+t))
            for w, m in shuffle(u,v).items():
                key = ((("A",w),) if w else ())+rest
                out[key] = out.get(key,0)+c*d*m
    return {k:v for k,v in out.items() if v}


def _all(u):
    return {((("A",u),) if u else ()): QQ.one()}


def _double(u):
    if sum(s for k, s in u) % 2:
        return product_model(odd_value(u))
    base, data = double_data(weight(u))
    out = {}
    for i, c in data[u].items():
        v = base[i]
        if all(s == 1 for k, s in v):
            add(out, _all(v), c)
        else:
            add(out, {(("B",v),): c})
            for a, b in word_symbol(v).items():
                y = tuple((q+1,1) for q in a)
                add(out, _all(y), c*b/word_symbol(y)[a])
    return out


@cache
def _decompose(u):
    if all(s == 1 for k,s in u):
        return _all(u)
    if len(u) == 1:
        return product_model(single(*u[0]))
    if len(u) == 2:
        return _double(u)
    if all(s == k-1 for k,s in u):
        return {(("A",tuple((k,1) for k,s in u[::-1])),): QQ((-1)**(weight(u)//2))}
    parts = list(_factors(u))
    if len(parts) == 1:
        return {(("X",u),): QQ.one()}
    left, right = u[:-len(parts[-1])], parts[-1]
    expansion = shuffle(left,right)
    row = _mul(_decompose(left),_decompose(right))
    for v, c in expansion.items():
        if v != u:
            add(row, _decompose(v), -c)
    return {j: d/expansion[u] for j,d in row.items() if d}


def _product_row(x):
    out = {}
    for m,b in element(x):
        v = {(): b}
        for tag,u in m:
            if tag == "E":
                t = _decompose(u)
            elif tag == "L":
                t = {((tag,u),): QQ.one()}
            elif tag in ("Z","F") and len(u)==1:
                q = u[0]
                if q%2:
                    k = q+1
                    t = {(("A",((k,1),)),): QQ(2)*(-1)**(k//2-1)/factorial(k-2)}
                else:
                    t = phi_dict(E.xi(q))
            else:
                raise ComparisonRequired("a comparison is needed to express this MZV in P")
            v = _mul(v,t)
        add(out,v)
    return out


def product_model(x):
    """Reduction in the shuffle algebra on the stated generators of P."""
    out = _product_row(x)
    if any(tag == "X" for m in out for tag,u in m):
        raise ComparisonRequired("this word needs identities beyond shuffle and double reduction")
    return out


def triple_presentation(x):
    """A partial reduction to independently selected lifts through length three.

    Isolate the all-one symbol from each remaining Lyndon triple. A
    nonzero residual in the redundant X coordinates is inconclusive.
    """
    out = _product_row(x)
    for m,c in tuple(out.items()):
        for tag,u in m:
            if tag!="X":
                continue
            if len(u)!=3 or len(m)!=1:
                raise ComparisonRequired("a higher-length comparison is needed")
            for a,b in word_symbol(u).items():
                v = tuple((q+1,1) for q in a)
                add(out,_all(v),c*b/word_symbol(v)[a])
    return out


def degree(m):
    return sum(len(u) if t=="A" else 2 if t=="X" else 1 for t,u in m)
