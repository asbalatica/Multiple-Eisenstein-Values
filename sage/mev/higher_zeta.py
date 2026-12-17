"""Selected independent multizeta generators outside Sage's basis table.

The primitive coordinate of each new generator is chosen to be zero.
The other coordinates are forced by proper contiguous cuts. See the
rank checks in tools/verify_z24.py before adding more generators.
"""
from functools import cache
from math import factorial

from sage.all import QQ

from .algebra import E, xi, ComparisonRequired
from ._kernels.equations import regular, bits
from .linear import Echelon, add, combine

G18 = (3,3,3,5,2,2)
G19 = ((3,3,3,3,7), (3,3,3,5,5), (3,3,5,3,5))
G20 = ((3,3,3,11), (3,3,5,9), (3,3,7,7), (3,3,9,5),
       (3,5,3,9), (3,5,5,7))
SELECTED = frozenset((G18,)+G19+G20)


@cache
def _regular_image(w):
    from .zetas import _zeta
    ans = {}
    for u,c in regular(w).items():
        add(ans,_zeta(u),c)
    return ans


@cache
def proper_image(v):
    """All normalized f-coefficients except the single primitive term.

    Proper odd cuts may reverse orientation. The regularized complement
    has length at least two. On the selected indices both pieces lie in
    already fixed lower weights.
    """
    w = bits(v)
    ends = '0'+w+'1'
    out = {}
    for k in range(3,len(w)-1,2):
        for a in range(len(w)-k+1):
            b = a+k
            left,right = ends[a],ends[b+1]
            if left==right:
                continue
            cut,rest = w[a:b],w[:a]+w[b:]
            if '1' not in rest or '0' not in rest:
                continue
            if left=='1':
                cut = cut[::-1]
            c = _regular_image(cut).get((k,),QQ.zero())
            if c:
                if left=='1':
                    c = -c
                add(out,{(k,)+u:d for u,d in _regular_image(rest).items()},c)
    return out


@cache
def length_four_lift():
    """Remove the unique six-letter coordinate at zeta weight 18."""
    c = proper_image(G18).get((3,)*6,QQ.zero())
    return xi(G18) - c*xi(3)**6/factorial(6)


@cache
def higher_section(n,d):
    """Invert a full higher symbol after subtracting its lower coordinates."""
    from .bases import ordered
    from .zetas import inverse_word, phi_dict
    if (n,d) not in ((18,4),(19,5)):
        raise ComparisonRequired(f"no higher section at weight {n}, degree {d}")
    keys = tuple(ordered(n+d,d))
    basis = []
    piv = Echelon()

    def insert(x):
        row = {}
        for m,c in phi_dict(x).items():
            u = m[0][1] if m else ()
            if len(u)==d and sum(u)==n:
                row[u] = c
            else:
                x -= c*inverse_word(u)
        if piv.insert(row,len(basis))[0]:
            basis.append(x)

    for q in keys:
        for i in range(1,d):
            insert(inverse_word(q[:i])*inverse_word(q[i:]))
    if n==18:
        for q in keys:
            insert(xi(q))
        insert(length_four_lift())
    else:
        for q in G19:
            insert(xi(q))
    if len(basis)!=len(keys):
        raise ArithmeticError(f"higher section at {n} has rank {len(basis)} of {len(keys)}")
    return {q:combine(basis,piv.clear({q:1})[1]) for q in keys}
