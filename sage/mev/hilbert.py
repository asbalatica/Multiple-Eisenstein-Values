"""Rational fixed-length series and their Hilbert quasi-polynomials.

The coefficient variable z records half the modular weight. Exact series
are kept separate from the analytic lower and upper series in Section 12.
"""
from functools import cache
from math import comb, lcm
from operator import index

from sage.all import QQ, ZZ, PolynomialRing

from .algebra import ComparisonRequired
from ._kernels.common import dims, divisors, mobius

_R = PolynomialRing(QQ,"z")
_K = _R.fraction_field()
z = _K.gen()
_one, _zero = _K.one(), _K.zero()
_A = z**2/(1-z)
_cusp = z**6/((1-z**2)*(1-z**3))
_B = z*_cusp/(1-z)
_N = PolynomialRing(QQ,"n")


@cache
def _multisets(c, multiplicity):
    """Coefficient of u^c in the modular product with one or both coordinates."""
    if c==0:
        return _one
    return sum((multiplicity*_B(z**i)*_multisets(c-i,multiplicity)
                for i in range(1,c+1)),_zero)/c


@cache
def _single_zeta_products(b):
    if not b:
        return _one
    return _single_zeta_products(b-1)*z**2/(1-z**b)


def _component(kind,r,j):
    if j<0 or j>r or r<0:
        return _zero
    if r==0:
        return _zero if kind=="Qind" else _one
    if kind=="M":
        if r==1:
            return _A
        if r==2:
            a = z**4/(1-z)
            if not j:
                return a
            if j==1:
                return a*(2+z/(1-z))+2*_B
            return a*(1/(1-z)+z/(1-z**2))
        raise ComparisonRequired("use the finite exact-weight Hilbert polynomial in longer lengths")
    if kind=="Qind" and j==r:
        return sum((mobius(d)*_A(z**d)**(r//d) for d in divisors(r)),_zero)/r
    if kind in ("calM","Qind","D","Z") and r>2:
        if kind in ("calM","D") and j==r:
            return _A**r
        if kind=="Z" and r==3 and j==2:
            # One modular period times one normalized odd zeta.
            return _A*_B
        if j<2:
            return _zero
        raise ComparisonRequired("the rational weight series for this piece needs "
                                 "additional ranks. Use hilbert_series for a finite cutoff.")
    b,c = 2*j-r,r-j
    if b<0:
        return _zero
    zm = _single_zeta_products(b) if kind=="S" else _A**b
    return zm*_multisets(c,1 if kind in ("S","Z") else 2)


def _name(kind):
    from .spaces import Space
    v = Space(kind,0,0)
    return "Qind" if v.ind else v.name


@cache
def weight_series(kind,r,j=None,*,cumulative=False):
    """Rational weight series at length r and optional coradical degree j.

    The coefficient of z^n has modular weight 2n. By default count the
    associated quotient in both cutoffs or the raw span for M. Use
    cumulative=True for the whole rectangle. The exact formulas cover
    P and S in every length, all spaces through length two, and the top
    degree of calM, D and Qind. For longer Z pieces use hilbert_series.
    """
    name = _name(kind)
    r = index(r)
    if j is not None:
        j = index(j)
    if cumulative and (name=="M" or kind.startswith("Q")):
        raise ValueError("use a filtered space for the cumulative series")
    if r<0 or (j is not None and j<0):
        return _zero
    out = _zero
    for l in (range(r+1) if cumulative else [r]):
        for h in (range(l+1) if j is None else [j]):
            out += _component(name,l,h)
    return out/(1-z) if cumulative else out


@cache
def _constant_term(b,j):
    """Degree-j Laurent coefficient of (1-zu)^(-b)(1-z/u)^(-b)."""
    if not b:
        return _K(1-j)
    q = 2*b-1
    num = sum(z**(2*k+j)*sum((-1)**i*comb(q,i)*comb(k-i+b-1,b-1)
                  *comb(k-i+j+b-1,b-1) for i in range(k+1)) for k in range(q))
    return num/(1-z**2)**q


@cache
def _upper_generators(s):
    """Closed upper exponents from the functional and cocycle equations."""
    if s==1:
        return _zero
    if s==2:
        return 2*_B+z*_cusp
    out = _zero
    for d in divisors(s):
        a = s//d
        X = z**d
        ident = X*(3*X-X**2)/(1-X)**2
        S = ident if d%2==0 else -X**2/(1+X)
        U = ident if d%3==0 else X*((1+X)/(1+X+X**2)-1)
        inv = X**a*sum(comb(a,b)*(-1)**(a-b)*(1+X)**b*
            (_constant_term(b,0)(X)-(0 if d>1 else _constant_term(b,1)(X)))
            for b in range(a+1))
        out += QQ(mobius(d))/s*(ident**a/6-S**a/2-2*U**a/3+inv)
    cut = (z**(2*s)*(1+2*dims(2*s))+z**(2*s+1)/(1-z)
           +2*z**(s-1)*(_cusp-sum(dims(2*j)*z**j for j in range(s+2))))
    return out-cut


@cache
def _upper_product(r):
    if r<0:
        return _zero
    if not r:
        return _one
    return sum(((_A**j+sum((j//d)*_upper_generators(j//d)(z**d)
                        for d in divisors(j)))*_upper_product(r-j)
                for j in range(1,r+1)),_zero)/r


def _upper(r):
    h = _upper_product
    return h(r)-z*_cusp*(h(r-2)-(_A+z)*h(r-3)+z*_A*h(r-4))


@cache
def hilbert_bound_series(r):
    """Pair of rational lower and upper series for dim calM(2n,r).

    The lower series uses the product subspace P. The upper one uses the
    closed analytic bound in the level-one manuscript. Their individual
    coefficients bound the cumulative dimensions.
    """
    r = index(r)
    return (weight_series("P",r,cumulative=True),
            sum((_upper(i) for i in range(r+1)),_zero)/(1-z))


def _binomial_poly(x,d):
    v = _N.one()
    for k in range(1,d+1):
        v *= (x+1-k)/k
    return v


class HilbertQuasipolynomial:
    """Exact coefficient formula for a rational series with cyclotomic poles.

    The polynomial part of the rational function accounts for the finite
    initial exceptions. Calling the object includes this correction. Each
    residue polynomial is a Sage polynomial in n, where w=2*n.
    """
    def __init__(self,series):
        self.series = _K(series)
        # Partial fractions keep residue calculations small even if the
        # least common multiple of all the pole orders is large.
        poly,parts = self.series.partial_fraction_decomposition()
        self.polynomial_part = _R(poly)
        self.threshold = max(0,int(self.polynomial_part.degree())+1)
        data = []
        for term in parts:
            den = term.denominator()
            factors = list(den.factor())
            if len(factors)!=1:
                raise ArithmeticError("partial fraction denominator has several factors")
            g,e = factors[0]
            p = int(g.monic().is_cyclotomic(certificate=True))
            if not p:
                raise ValueError("the rational series has a non-cyclotomic pole")
            numer = _R(term*(1-z**p)**int(e))
            data.append((p,int(e),numer))
        self._data = tuple(data)
        self.period = lcm(*(p for p,e,y in data)) if data else 1
        self.degree = max((e-1 for p,e,y in data),default=-1)
        self._pieces = {}

    def __repr__(self):
        return ("Hilbert quasi-polynomial in n = w/2 with period "
                f"{self.period}, degree {self.degree}, valid for n >= {self.threshold}")

    def piece(self,i):
        """Eventual polynomial in n on the residue i modulo the period."""
        i = index(i)%self.period
        if i not in self._pieces:
            h = _N.zero()
            n = _N.gen()
            for p,e,y in self._data:
                for k in range(i%p,int(y.degree())+1,p):
                    if y[k]:
                        h += y[k]*_binomial_poly((n-k)/p+e-1,e-1)
            self._pieces[i] = h
        return self._pieces[i]

    __getitem__ = piece

    def pieces(self):
        return tuple(self.piece(i) for i in range(self.period))

    def __call__(self,n):
        n = index(n)
        if n<0:
            return ZZ.zero()
        return ZZ(self.piece(n)(n)+self.polynomial_part[n])

    def at_weight(self,w):
        """Coefficient at an actual even modular weight, zero at odd weights."""
        w = index(w)
        return self(w//2) if not w%2 else ZZ.zero()


def hilbert_quasipolynomial(kind,r,j=None,*,cumulative=False):
    """Fixed-length Hilbert quasi-polynomial, including initial exceptions."""
    return HilbertQuasipolynomial(weight_series(kind,r,j,cumulative=cumulative))


def hilbert_quasipolynomial_bounds(r):
    """Lower and upper Hilbert quasi-polynomials for the full rectangle."""
    return tuple(HilbertQuasipolynomial(a) for a in hilbert_bound_series(r))


# Cumulative upper coefficients from the joint Manin and binary matrices
# in mev-bounds/results/tables.txt. The rational formula works beyond the
# stored minors. These are bounds for the full rectangle only.
_joint_upper = {(22,4):266,(22,5):272,
                (24,4):555,(24,5):576,(24,6):577}


@cache
def analytic_upper(w,r):
    """Closed upper coefficient, sharpened by the available joint matrices."""
    if min(w,r)<0:
        return 0
    n = w//2
    r = min(r,w//4)
    if (2*n,r) in _joint_upper:
        return _joint_upper[2*n,r]
    upper = hilbert_bound_series(r)[1]
    f,g = upper.numerator(),upper.denominator()
    a = []
    for i in range(n+1):
        c = f[i]-sum(g[k]*a[i-k] for k in range(1,min(i,int(g.degree()))+1))
        a.append(ZZ(c/g[0]))
    return a[-1]
