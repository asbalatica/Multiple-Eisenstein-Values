"""Sage's motivic f-alphabet, with the real Tate factor removed."""
from functools import cache
from math import factorial
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import gzip
import json

from sage.all import QQ, bernoulli, prod, PolynomialRing
from sage.modular.multiple_zeta import (Multizeta, Multizetas, F_algebra,
    B_data, extend_multiplicative_basis, rho_matrix_inverse)

from .algebra import E, xi, fword, L, costs, ComparisonRequired, NotInSpace
from ._kernels.common import shuffle

SAGE_MAX_WEIGHT = len(B_data)-1


@cache
def _cuts():
    """An independent rational computation of Sage's cuts through depth five."""
    path = Path(__file__).resolve().parent/"data"/"cuts18.json.gz"
    if not path.exists():
        return {},{}
    with gzip.open(path) as f:
        a = json.load(f)
    if [[list(map(int,v)) for v in r] for r in B_data[:18]]!=a["basis"]:
        return {},{}
    return ({tuple(v):row for v,row in a["phi"]},
            {tuple(v):row for n in ("17","18") for v,row in a[n]})


@cache
def _table(n):
    """Load the short basis change when the installed Sage basis agrees."""
    path = Path(__file__).resolve().parent/"data"/("sage-zeta-%02d.json.gz" % n)
    if not path.exists() or n > SAGE_MAX_WEIGHT:
        return {}, {}
    with gzip.open(path) as f:
        tab = json.load(f)
    if list(map(tuple, tab["basis"])) != list(map(tuple, B_data[n])):
        return {}, {}
    back = {tuple(v): terms for v, terms in tab["inverse"]}
    forward = {tuple(v): {tuple(u): QQ(c) for u,c in terms}
               for v, terms in tab["phi"]}
    return forward, back


def _supported(n):
    if n > SAGE_MAX_WEIGHT:
        raise ComparisonRequired(
            "this Sage installation supplies the multizeta basis through zeta "
            f"weight {SAGE_MAX_WEIGHT}. The requested weight is {n}. Use "
            "f-words for symbolic computations or supply a comparison.")


def _add(row, key, c):
    if c:
        row[key] = row.get(key, 0)+c
        if not row[key]:
            del row[key]


@cache
def _zeta(v):
    """Coefficients of xi(v) in the normalized f-word basis."""
    if len(v) == 1:
        n = v[0]
        if n % 2:
            return {v: QQ.one()}
        return {(): abs(bernoulli(n))/(2*factorial(n))}
    cached = _table(sum(v))[0]
    if v in cached:
        return cached[v]
    if sum(v)<=18:
        from ._kernels.equations import canon
        row = _cuts()[0].get(canon(v))
        if row is not None:
            return {tuple(a):QQ(c) for a,c in row}
    if sum(v)>SAGE_MAX_WEIGHT:
        from ._kernels.equations import canon
        from .higher_zeta import SELECTED, proper_image
        if canon(v) in SELECTED:
            return proper_image(canon(v))
        from .low_depth import extended_phi
        return extended_phi(v)
    f = Multizeta(*v).phi()
    return {tuple(map(int, u)): QQ(c)/24**int(a) for (a, u), c in f if c}


@cache
def _phi_factors(m):
    """Product of normalized zeta factors, preserving shuffle multiplicity."""
    v = {(): QQ.one()}
    rest = []
    for tag, u in m:
        if tag not in ("Z", "F"):
            rest.append((tag, u))
            continue
        w = {}
        for a, b in v.items():
            for y, z in (_zeta(u) if tag == "Z" else {u: QQ.one()}).items():
                for s, c in shuffle(a, y).items():
                    _add(w, s, c*b*z)
        v = w
    return {tuple(sorted(((("F", a),) if a else ())+tuple(rest))): b
            for a, b in v.items()}


def phi_dict(expr):
    """Also works over the polynomial ring in remaining cusp coordinates."""
    if any(t=="Z" and len(v) in (4,5) and sum(v)>18 for m,c in expr for t,v in m):
        from .low_depth import pair_section, triple_section
        from .higher_zeta import SELECTED
        z = E.zero()
        for m,c in expr:
            term = E(c)
            for t,v in m:
                atom = E._atom(t,v)
                if t=="Z" and sum(v)>18 and v not in SELECTED:
                    if len(v)==4 and sum(v)%2==0:
                        atom = pair_section(sum(v))[1].get(v,atom)
                    elif len(v)==5 and sum(v)%2:
                        atom = triple_section(sum(v))[1].get(v,atom)
                term *= atom
            z += term
        expr = z
    out = {}
    for m, c in expr:
        for k, a in _phi_factors(m).items():
            _add(out, k, c*a)
    return out


def phi(expr):
    return E._from_dict(phi_dict(expr))


def single_products(row,w=None,r=None):
    """Invert symmetric shuffle orbits, including the repeated-letter factors.

    The input is an f-coordinate dictionary. A nonsymmetric orbit returns
    None. No inversion of a multiple-zeta change of basis is necessary.
    """
    groups = {}
    for m,c in row.items():
        u,tail = (m[0][1],m[1:]) if m and m[0][0]=="F" else ((),m)
        if any(t!="L" for t,v in tail):
            return None
        v,l = costs(m)
        if (w is not None and v>w) or (r is not None and l>r):
            return None
        key = tuple(sorted(u)),tail
        old,count = groups.get(key,(c,0))
        if old!=c:
            return None
        groups[key] = c,count+1
    out = E.zero()
    for (a,tail),(c,count) in groups.items():
        mult = prod(factorial(i) for i in Counter(a).values())
        if count*mult!=factorial(len(a)):
            return None
        out += (QQ(c)/mult)*E.monomial(tail)*E.prod(xi(v) for v in a)
    return out


@cache
def inverse_word(u):
    """Use Sage's rho inverse in its multiplicative basis, avoiding a large shuffle."""
    if not u:
        return E.one()
    if len(u) == 1:
        return xi(u)
    if len(set(u)) == 1:
        return xi(u[0])**len(u)/factorial(len(u))
    n = sum(u)
    if n in (17,18):
        data = _cuts()[1].get(u)
        if data is not None:
            return E.sum(QQ(c)*prod((xi(a) for a in mon), E.one())
                         for mon,c in data)
    if n>SAGE_MAX_WEIGHT and len(u)==2:
        from .low_depth import pair_section
        return pair_section(n)[0][u]
    if n>SAGE_MAX_WEIGHT and len(u)==3:
        from .low_depth import triple_section
        return triple_section(n)[0][u]
    if n>SAGE_MAX_WEIGHT and (n,len(u)) in ((18,4),(19,5)):
        from .higher_zeta import higher_section
        return higher_section(n,len(u))[u]
    _supported(n)
    back = _table(n)[1]
    if u in back:
        return E.sum(QQ(c)*prod((xi(a) for a in mon), E.one())
                     for mon, c in back[u])
    A = F_algebra(QQ)
    v = A.monomial(A.basis().keys()((0, list(u)))).homogeneous_to_vector()
    coeffs = v*rho_matrix_inverse(n)
    basis = extend_multiplicative_basis(B_data, n)
    out = E.zero()
    for c, mon in zip(coeffs, basis, strict=True):
        if c:
            # f_2 = zeta(2), hence xi(2) = 1/24.
            out += c*prod((QQ(1)/24 if tuple(a) == (2,) else xi(a))
                          for a in mon)
    return out


def expand_f(expr):
    """Convert f-words into compact, ordinary multizeta expressions."""
    if all(t in ("F","L") for m,c in expr for t,u in m):
        a = single_products(phi_dict(expr))
        if a is not None:
            return a
    out = E.zero()
    for m, c in expr:
        term = E(c)
        for tag, u in m:
            term *= inverse_word(u) if tag == "F" else E._atom(tag, u)
        out += term
    return out


def reduce_multizetas(expr):
    """Apply Sage's multizeta reduction to each zeta factor before multiplication.

    Factorwise reduction also works for products of arbitrarily high total
    weight when each individual factor is supported by the Sage algorithm.
    """
    if all(t in ("F","L") for m,c in expr for t,u in m):
        return expand_f(expr)
    if any(t=="Z" and len(v)>2 and sum(v)>SAGE_MAX_WEIGHT
           for m,c in expr for t,v in m):
        # Preserve the independent generators as factors. A separate
        # lower-weight section can involve several indices whose images
        # have only been determined in a particular linear combination.
        from .higher_zeta import SELECTED
        grouped = {}
        for m,c in expr:
            fixed = tuple(a for a in m if a[0]=="Z" and a[1] in SELECTED)
            rest = tuple(a for a in m if a not in fixed)
            grouped.setdefault(fixed,{})[rest] = c
        if any(grouped):
            return E.sum(E.monomial(k)*reduce_multizetas(E._from_dict(v))
                         for k,v in grouped.items())
        # Cancel the depth-four lifts before taking the two-letter section.
        # At weight 18 the selected depth-four generator can itself be
        # necessary. In this case retain that explicit generator.
        try:
            return expand_f(phi(expr))
        except ComparisonRequired:
            if any(t=="Z" and sum(v)>18 and len(v)>2
                   for m,c in expr for t,v in m):
                raise
    out = E.zero()
    for m, c in expr:
        term = E(c)
        for tag, u in m:
            if tag == "F":
                term *= inverse_word(u)
            elif tag == "Z" and (len(u)<=2 or sum(u)<=SAGE_MAX_WEIGHT):
                term *= sum((b*inverse_word(v) for v, b in _zeta(u).items()), E.zero())
            else:
                term *= E._atom(tag, u)
        out += term
    return out


@dataclass(frozen=True, eq=False)
class MultizetaFactors:
    """Sum of products with genuine native Sage multizetas as factors.

    Each term is (rational coefficient, tuple of native zetas, exponent
    of T, tuple of modular labels). This avoids a polynomial constructor
    calling Sage's motivic zero test beyond its supported weights.
    """
    terms: tuple

    @classmethod
    def from_explicit(cls,expr):
        data = []
        for m,c in expr:
            if any(t not in ("Z","L") for t,v in m):
                raise NotInSpace("a non-explicit period remains")
            indices = [v for t,v in m if t=="Z"]
            data.append((c,tuple(Multizeta(*v) for v in indices),
                         sum(map(sum,indices)),tuple(v for t,v in m if t=="L")))
        return cls(tuple(data))

    def to_mev(self):
        out = E.zero()
        for c,zetas,n,labels in self.terms:
            if any(z.parent() is not Multizetas(QQ) for z in zetas):
                raise TypeError("expected native Sage multizeta factors")
            weights = [{sum(v) for v,b in z} for z in zetas]
            if not all(weights):
                continue
            if any(len(u)!=1 for u in weights) or sum(next(iter(u)) for u in weights)!=n:
                raise ValueError("the power of T must equal the total zeta weight")
            out += c*E.prod(E.from_multizeta(z) for z in zetas)*E.prod(L(*v) for v in labels)
        return out

    def coefficients(self):
        return sage_coefficients(self.to_mev())


def _native_product(indices):
    """Use the convergent stuffle for long products outside the basis table."""
    M = Multizetas(QQ)
    if len(indices)<2 or sum(map(sum,indices))<=SAGE_MAX_WEIGHT:
        return prod((Multizeta(*v) for v in indices),M.one())
    from ._kernels.equations import stuffle
    row = {():1}
    for v in indices:
        ans = Counter()
        for u,a in row.items():
            for w,b in stuffle(u,v).items():
                ans[w] += a*b
        row = ans
    return M.sum(c*Multizeta(*u) for u,c in row.items())


def sage_coefficients(expr):
    """Return {(tuple of L indices, zeta weight): native Sage Multizeta}.

    A term with key (labels,N) is the indicated product times the returned
    coefficient divided by (2*pi)^N. Repeated labels are retained.
    """
    out = {}
    M = Multizetas(QQ)
    for m, c in expr:
        labels = []
        indices = []
        n = 0
        for tag, v in m:
            if tag == "L":
                labels.append(v)
            elif tag == "Z":
                n += sum(v)
                indices.append(v)
            else:
                raise NotInSpace("a non-explicit period remains")
        key = (tuple(labels), n)
        out[key] = out.get(key, M.zero())+c*_native_product(indices)
    return out


def multizeta_polynomial(coefficients):
    """Sage polynomial over Multizetas(QQ) with T = 1/(2*pi).

    A variable Ld_j_a denotes the normalized modular value L(d,j,a).
    Every coefficient is a native motivic multiple zeta value. A numerator
    of weight N occurs with exactly T^N, including when products are taken.
    """
    if any(n>SAGE_MAX_WEIGHT for factors,n in coefficients):
        raise ComparisonRequired("the native polynomial zero test stops at zeta weight "
                                 f"{SAGE_MAX_WEIGHT}. Use a factored multizeta expansion.")
    labels = sorted({v for factors,n in coefficients for v in factors})
    M = Multizetas(QQ)
    names = ("T",)+tuple("L%d_%d_%d"%v for v in labels)
    R = PolynomialRing(M,names=names)
    data = {}
    for (factors,n),a in coefficients.items():
        key = (n,)+tuple(factors.count(v) for v in labels) if labels else n
        data[key] = a
    return R(data)


def from_multizeta_polynomial(x):
    """Read normalized homogeneous coefficients and retain all modular factors."""
    import re
    R = x.parent()
    if R.base_ring() is not Multizetas(QQ) or R.variable_names()[:1]!=("T",):
        raise TypeError("expected a polynomial over Multizetas(QQ) with first variable T")
    factors = []
    for name in R.variable_names()[1:]:
        matched = re.fullmatch(r"L(\d+)_(\d+)_(\d+)",name)
        if not matched:
            raise ValueError("expected an L variable with indices d, j and a")
        factors.append(L(*map(int,matched.groups())))
    result = E.zero()
    for exps,a in x.dict().items():
        n,*powers = tuple(exps) if factors else (exps,)
        if any(sum(v)!=n for v,c in a):
            raise ValueError("the power of T must equal the weight of its zeta coefficient")
        result += E.from_multizeta(a)*E.prod(x**p for x,p in zip(factors,powers,strict=True))
    return result
