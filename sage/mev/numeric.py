"""Independent Fourier integration for real tangential Eisenstein periods."""
from functools import lru_cache
from math import ceil, log2, factorial
from operator import index

from sage.all import QQ, ZZ, RealField, bernoulli, pari, PolynomialRing

from .algebra import E, MEV, element, L, weight
from ._kernels.brown_numeric import (MEVResult, multiple_eisenstein_value,
                                     multiple_eisenstein_values)
from ._kernels.mzv_fixed import multiple_zeta_batch


def _precision(prec, digits):
    if digits is not None and prec is not None:
        raise ValueError("supply digits or prec, not both")
    if digits is not None:
        if index(digits) < 1:
            raise ValueError("digits must be positive")
        return int(ceil((digits+1)*log2(10)))
    p = 53 if prec is None else index(prec)
    if p < 2:
        raise ValueError("prec must be at least 2 bits")
    return p


@lru_cache(maxsize=128)
def _fourier(k, n):
    v = [0]*(n+1)
    for d in range(1, n+1):
        a = d**(k-1)
        for j in range(d, n+1, d):
            v[j] += a
    return (-bernoulli(k)/(2*k),)+tuple(v[1:])


def _cutoff(bits, w):
    # The n-th polynomial moment carries powers of n. Include a guard for
    # the convolution, and ensure n is well past its maximum.
    n = max(w, int(ceil(bits/9)))
    while 9*n < bits+(w+2)*log2(n+1)+16:
        n += 1
    return n


@lru_cache(maxsize=32)
def _powers(bits, n):
    R = RealField(bits)
    tau = 2*R.pi()
    return (R, tau, tuple((-i*tau).exp() for i in range(n+1)),
            (R.zero(),)+tuple(1/(i*tau) for i in range(1, n+1)))


@lru_cache(maxsize=160)
def _tail(u, bits, n):
    """Polynomials P_j(t) for the regularized interval t < t_1 < ... < infinity.

    Its value is sum_j P_j(t)*exp(-2*pi*j*t). The primitive at frequency
    zero has zero constant in t, as required by the tangent at infinity.
    """
    R, tau, decay, inv = _powers(bits, n)
    if not u:
        return ((R.one(),),)+((),)*n
    (k, s), suffix = u[0], u[1:]
    prev = _tail(suffix, bits, n)
    a = _fourier(k, n)
    deg = sum(j for _, j in u)
    # Frequency convolution with the next G_k, independently in each
    # degree of t. Polynomial multiplication uses Sage's real coefficients.
    T = PolynomialRing(R, "q")
    # MPFR's dense polynomial constructor reads bare Python integers as
    # machine longs. Divisor sums can already exceed that in weight 14.
    f = T([R(b) for b in a])
    coeffs = [(f*T([p[i] if i < len(p) else 0 for p in prev])).truncate(n+1)
              for i in range(deg-s+1)]
    const = (R.zero(),)*s+tuple(-p[0]/(i+s) for i, p in enumerate(coeffs))
    out = [const]
    for j in range(1, n+1):
        # 2*pi*j*P - P' = t^(s-1) * (G_k * suffix)_j
        x = R.zero()
        pol = [x]*deg
        for i in range(deg-1, -1, -1):
            b = coeffs[i-s+1][j] if i >= s-1 else 0
            x = (b+(i+1)*x)*inv[j]
            pol[i] = x
        out.append(tuple(pol))
    return tuple(out)


@lru_cache(maxsize=2048)
def _at_one(u, bits, n):
    R, tau, decay, inv = _powers(bits, n)
    return sum((sum(p, R.zero())*q for p, q in zip(_tail(u, bits, n), decay)),
               R.zero())


def _integral(u, bits, n):
    """Split at 1 and invert the left segment, reversing its order."""
    out = RealField(bits).zero()
    for j in range(len(u)+1):
        left = tuple((k, k-s) for k, s in reversed(u[:j]))
        out += (-1)**(weight(left)//2)*_at_one(left, bits, n)*_at_one(u[j:], bits, n)
    return out


@lru_cache(maxsize=64)
def _cusp(d, a, n):
    # Delta^a E4^b E6^e, with leading term q^a.
    e = (d//2) % 2
    b = (d-12*a-6*e)//4
    T = PolynomialRing(ZZ, "q")
    x = T([1]+[240*v for v in _fourier(4, n)[1:]])
    y = T([1]+[-504*v for v in _fourier(6, n)[1:]])
    delta = T([ZZ(z)//1728 for z in (x**3-y**2).truncate(n+1).list()])
    f = T.one()
    for base, exponent in ((delta, a), (x, b), (y, e)):
        for _ in range(exponent):
            f = (f*base).truncate(n+1)
    return tuple(f[i] for i in range(n+1))


def _modular(d, j, a, bits, n):
    R, tau, decay, inv = _powers(bits, n)
    value = R.zero()
    for m, c in enumerate(_cusp(d, a, n)):
        if not c:
            continue
        x = m*tau
        pos = decay[m]*inv[m]
        for h in range(1, d+j):
            pos = (decay[m]+h*pos)*inv[m]
        # Reflection also requires integral_1^infty t^(-j-1) exp(-x*t) dt.
        neg = R(pari.eint1(pari(x), precision=bits))
        for h in range(1, j+1):
            neg = (decay[m]-x*neg)/h
        value += c*(pos+(-1)**(d//2)*neg)
    return value/tau**(j+1)


@lru_cache(maxsize=3200)
def _atom(t, u, bits, n):
    R = RealField(bits)
    if t == "E":
        return _integral(u, bits, n)
    if t == "L":
        return _modular(*u, bits, n)
    if t == "F":
        from .zetas import inverse_word
        return _value(inverse_word(u), bits, n)
    if t == "Z":
        if len(u) == 1:
            v = R(u[0]).zeta()
        else:
            # PARI uses descending summation indices.
            v = R(pari.zetamult(list(reversed(u)), precision=bits))
        return v/(2*R.pi())**sum(u)
    raise ValueError("unknown period")


def _value(expr, bits, n, boisan=False):
    R = RealField(bits)
    out = R.zero()
    for m, c in expr:
        x = R(c)
        for t, u in m:
            if boisan and t=="E":
                from .boisan import integral
                x *= integral(u,bits,n)
            else:
                x *= _atom(t, u, bits, n)
        out += x
    return out


def _from_mp(R, x):
    sign, mantissa, exponent, _ = x._mpf_
    return R((-1)**sign)*R(ZZ(mantissa))*R(2)**int(exponent)


def _brown_value(expr, bits, split):
    """The companion MEV evaluator and its path-at-one-half MZV routine."""
    R = RealField(bits)
    digits = int(ceil(bits/log2(10)))+6
    atoms = {key for m,c in expr for key in m}
    mzvs = [u for tag,u in atoms if tag=="Z"]
    data = multiple_zeta_batch(mzvs,dps=digits) if mzvs else {}
    vals = {}
    for tag,u in atoms:
        if tag == "E":
            k,s = zip(*u)
            value = _from_mp(R, multiple_eisenstein_value(k,s,dps=digits,split=str(split)))
        elif tag == "Z":
            value = _from_mp(R,data[u])/(2*R.pi())**sum(u)
        elif tag == "L":
            value = _modular(*u,bits,_cutoff(bits,u[0]+2*u[1]+2))
        elif tag == "F":
            from .zetas import inverse_word
            value = _brown_value(inverse_word(u),bits,split)
        vals[tag,u] = value
    out = R.zero()
    for m,c in expr:
        x = R(c)
        for atom in m:
            x *= vals[atom]
        out += x
    return out


def evaluate(x, prec=None, digits=None, *, terms=None, algorithm=None, split=None):
    """Fourier integration, adaptive Brown integration, or an independent check."""
    if algorithm not in (None, "fourier", "check", "brown", "boisan"):
        raise ValueError("algorithm must be 'fourier', 'brown', 'boisan' or 'check'")
    if split is not None and algorithm not in ("brown", "check"):
        raise ValueError("split is used by algorithm='brown' or 'check'")
    p = _precision(prec, digits)
    x = element(x)
    w = x.weight()
    height = max((max(c.numerator().nbits(), c.denominator().nbits())
                  for _, c in x), default=0)
    bits = p+48+height+int(ceil(w*log2(w+2)))
    if algorithm == "brown":
        if terms is not None:
            raise ValueError("the adaptive Brown algorithm chooses its own cutoff")
        return RealField(p)(_brown_value(x,bits,1 if split is None else split))
    n = _cutoff(bits, w) if terms is None else index(terms)
    if n < 1:
        raise ValueError("terms must be positive")
    v = _value(x, bits, n, boisan=algorithm=="boisan")
    if algorithm == "check":
        other = _brown_value(x,bits+40,"1.125" if split is None else split)
        if abs(other-v) > (1+abs(other))*RealField(bits)(2)**(-p):
            raise ArithmeticError("precision check failed, increase terms or precision")
        v = other
    return RealField(p)(v)


def modular_l_value(d, j=0, a=1, *, prec=None, digits=None, normalized=True):
    """L(f,d+j). With normalized=True return the period of Section 19."""
    p = _precision(prec, digits)
    value = evaluate(L(d, j, a), prec=p+24)
    if not normalized:
        value *= (2*value.parent().pi())**(d+2*j+1)/factorial(d+j-1)
    return RealField(p)(value)


def clear_numerical_cache():
    from .boisan import clear_cache
    clear_cache()
    for fun in (_fourier, _powers, _tail, _at_one, _cusp, _atom):
        fun.cache_clear()
