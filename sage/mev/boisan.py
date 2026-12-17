"""M. Boisan, tel-05677029v1, Chapter 5, specialized to level one.

The input and output are real Mellin coordinates. The imaginary-coordinate
factors in Proposition 5.1.1 combine to give (-1)^(sum(k_i)/2) on a prefix.
The two-term recurrence of Proposition 5.1.2 keeps the zero Fourier modes
outside the decaying primitives of Lemma 5.2.1.
"""
from functools import lru_cache
from sage.all import RealField, PolynomialRing
from .algebra import word, weight
from .numeric import _fourier, _powers, _precision, _cutoff


@lru_cache(maxsize=128)
def _decaying(u,bits,n):
    """Integral from t to infinity of the regularized word R(u).

    Each entry is a polynomial in q indexed by a power of t. At positive
    length these polynomials have zero constant coefficient.
    """
    R, tau, decay, inv = _powers(bits,n)
    T = PolynomialRing(R,"q")
    if not u:
        return (T.one(),)
    k,s = u[0]
    a = _fourier(k,n)
    f = T([R(c) for c in a])
    total = sum(b for d,b in u)
    inputs = [T.zero() for _ in range(total)]
    # R(f_1...f_r) = f_1 R(f_2...f_r) - f_r^infinity R(f_1...f_{r-1}).
    for d,p in enumerate(_decaying(u[1:],bits,n)):
        inputs[d+s-1] += (p*f).truncate(n+1)
    l,h = u[-1]
    c = R(_fourier(l,n)[0])
    for d,p in enumerate(_decaying(u[:-1],bits,n)):
        inputs[d+h-1] -= c*p
    out = [None]*total
    above = T.zero()
    for d in reversed(range(total)):
        p = inputs[d]+(d+1)*above
        if p[0]:
            raise ArithmeticError("the decaying integrand retained a constant mode")
        above = T([R.zero()]+[p[j]*inv[j] for j in range(1,n+1)])
        out[d] = above
    return tuple(out)


@lru_cache(maxsize=400)
def _regularized(u,bits,n):
    R, tau, decay, inv = _powers(bits,n)
    out, tail, h = R.zero(), R.one(), 0
    for j in range(len(u),-1,-1):
        p = sum(_decaying(u[:j],bits,n))
        out += tail*sum((p[m]*decay[m] for m in range(n+1)),R.zero())
        if j:
            k,s = u[j-1]
            h += s
            tail *= -R(_fourier(k,n)[0])/h
    return out


@lru_cache(maxsize=1000)
def integral(u,bits,n):
    out = RealField(bits).zero()
    for j in range(len(u)+1):
        rev = tuple((k,k-s) for k,s in reversed(u[:j]))
        out += (-1)**(weight(rev)//2)*_regularized(rev,bits,n)*_regularized(u[j:],bits,n)
    return out


def boisan_value(*indices,prec=None,digits=None,terms=None):
    """Evaluate one word by regularization followed by decaying primitives."""
    u = word(*indices)
    p = _precision(prec,digits)
    bits = p+60+weight(u)*max(1,weight(u).bit_length())
    n = _cutoff(bits,weight(u)) if terms is None else int(terms)
    if n<1:
        raise ValueError("terms must be positive")
    return RealField(p)(integral(u,bits,n))


def clear_cache():
    for f in (_decaying,_regularized,integral):
        f.cache_clear()
