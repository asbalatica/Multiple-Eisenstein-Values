"""Sage-style conversions, odd-letter operators and numerical evaluation."""
from operator import index

from sage.all import QQ, vector, matrix, pari
from sage.structure.unique_representation import UniqueRepresentation
from sage.modular.multiple_zeta import Multizeta, Multizetas, F_algebra

from .algebra import E, MEV, L, xi, fword, word, element, ComparisonRequired
from .numeric import evaluate, clear_numerical_cache
from .zetas import phi, expand_f, inverse_word, sage_coefficients


def phi_on_basis(u):
    """Explicit normalized comparison of one critical Mellin word."""
    return MEV(u).phi()


def phi_on_multiplicative_basis(factors):
    """Take the normalized f-image of a product of MEVs."""
    return phi(E.prod(phi_on_basis(u) for u in factors))


def coeff_phi(u,k):
    """Coefficient of the single normalized letter f_k in a Mellin word."""
    return phi_on_basis(u).monomial_coefficients().get((("F",(index(k),)),),QQ.zero())


def D_on_compo(k,compo):
    """Apply the odd-letter derivation directly to a critical composition."""
    return odd_derivative(MEV(compo),k)


def rho_matrix_inverse(w,r=None,*,basis=None):
    """Inverse change of basis from explicit lifts to the formal Z basis.

    A row vector of formal Z coordinates multiplied by this matrix gives
    coordinates in the supplied lifts. The default lifts are those of Z.
    """
    from .spaces import Z
    r = w//4 if r is None else r
    V = Z(w,r,formal=True)
    if basis is None:
        basis = Z(w,r).basis()
    A = V.matrix(basis)
    if not A.is_square() or not A.is_invertible():
        raise ValueError("the supplied elements do not form a basis of Z")
    B = A.inverse()
    B.set_immutable()
    return B


def rho_inverse(x):
    """Convert real normalized f-words to ordinary multizetas.

    A native Sage F_algebra element is first normalized by its weight.
    Products of single modular values are carried as coefficients.
    """
    if hasattr(x,"parent") and x.parent() is F_algebra(QQ):
        x = E.from_f_alphabet(x)
    return expand_f(element(x))


def odd_derivative(x,k):
    """Delete an initial f_k from the explicit normalized f-alphabet.

    This acts on Z expressions, leaving the formal L variables constant.
    It has no implicit extension to general cuspidal periods.
    """
    k = index(k)
    if k<3 or k%2==0:
        raise ValueError("the chosen letter must be odd and at least 3")
    result = E.zero()
    for m,c in element(x).phi():
        if m and m[0][0]=="F" and m[0][1][0]==k:
            result += c*fword(m[0][1][1:])*E.monomial(m[1:])
    return result


def single_valued_coefficients(x):
    """Apply Sage's single-valued map to the unnormalized MZV numerators.

    The lift is part of this operation. In particular xi(2) gives zero,
    whereas the equal real period 1/24 has rational numerator 1/24. There
    is no single-valued map on the specialization f2 = 1/24.
    """
    from .reduction import explicit
    raw = sage_coefficients(expand_f(explicit(x)))
    ans = {}
    for key,c in raw.items():
        if key[1]==0:
            ans[key] = c
        else:
            ans[key] = c.single_valued()
    return ans


def single_valued(x):
    """Apply the single-valued map on the displayed MZV lift only."""
    return E.sum(E.prod(L(*v) for v in labels)*E.from_multizeta(c)
                 for (labels,n),c in single_valued_coefficients(x).items())


def native_brown_coefficients(x):
    """Express each MZV numerator in Sage's Hoffman (2,3) basis."""
    return {(m,n):a.simplify_full() if n else a
            for (m,n),a in element(x).multizeta_coefficients().items()}


class MultiEisensteinValues(UniqueRepresentation):
    """Callable numerical engine with a configurable default precision.

    EXAMPLES::

        sage: from mev import MultiEisensteinValues
        sage: values = MultiEisensteinValues()
        sage: values(((4,1),(6,2))).parent()
        Real Field with 53 bits of precision
    """
    def __init__(self):
        self.prec = 53
        self.max_weight = 0

    def __repr__(self):
        return f"Level-one numerical Eisenstein values at {self.prec} bits"

    def reset(self, max_weight=0, prec=53):
        if index(max_weight)<0 or index(prec)<2:
            raise ValueError("use a nonnegative weight and at least two bits")
        clear_numerical_cache()
        self.max_weight = index(max_weight)
        self.prec = index(prec)

    def update(self, max_weight, prec):
        """Raise defaults without discarding the shared Fourier cache."""
        self.max_weight = max(self.max_weight,index(max_weight))
        self.prec = max(self.prec,index(prec))

    def __call__(self, indices, prec=None, *, digits=None, reverse=False, **kw):
        x = element(indices)
        if reverse:
            x = x.reversal()
        if prec is None and digits is None:
            prec = self.prec
        self.max_weight = max(self.max_weight,x.weight())
        return evaluate(x,prec=prec,digits=digits,**kw)

    def batch(self, indices, **kw):
        return tuple(self(u,**kw) for u in indices)

    def pari_eval(self,index,**kw):
        """Return the MEV evaluation as a PARI real at the selected precision."""
        return pari(self(index,**kw))


Values = MultiEisensteinValues()
