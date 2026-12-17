"""The level-one shuffle algebra and its explicit period expressions."""
from itertools import product
from operator import index

from sage.all import (QQ, CombinatorialFreeModule, CommutativeAlgebras,
                      Parent, UniqueRepresentation, Compositions)
from sage.categories.infinite_enumerated_sets import InfiniteEnumeratedSets

from ._kernels.common import compositions, dims, shuffle


class ComparisonRequired(NotImplementedError):
    """A joint comparison or an additional exact identity is needed."""


class NotInSpace(ValueError):
    """The requested expression has a nonzero component outside this space."""


def _integers(v):
    if len(v) == 1 and isinstance(v[0], (list, tuple)):
        v = v[0]
    return tuple(map(index, v))


def word(*args):
    """Read pairs or the flat (k1,...,kr,s1,...,sr) convention."""
    if len(args) == 1 and isinstance(args[0], (list, tuple)):
        args = args[0]
    if not args:
        return ()
    if isinstance(args[0], (list, tuple)):
        if any(not isinstance(x, (tuple, list)) or len(x) != 2 for x in args):
            raise ValueError("use (k,s) pairs or MEV.from_lists(weights, exponents)")
        u = tuple((index(k), index(s)) for k, s in args)
    else:
        a = _integers(args)
        if len(a) % 2:
            raise ValueError("a flat index must have equally many weights and exponents")
        u = tuple(zip(a[:len(a)//2], a[len(a)//2:]))
    if any(k < 4 or k % 2 or s < 1 or s >= k for k, s in u):
        raise ValueError("level one requires even k >= 4 and 1 <= s < k")
    return u


def words(w, r, filtered=False):
    """Yield critical words of exact weight and length, or in the rectangle."""
    w, r = index(w), index(r)
    if min(w, r) < 0:
        return
    if filtered:
        for v in range(0, w+1, 2):
            for l in range(min(r, v//4)+1):
                yield from words(v, l)
    elif not w % 2 and 4*r <= w:
        for ks in compositions(w, r):
            for ss in product(*(range(1, k) for k in ks)):
                yield tuple(zip(ks, ss))


def weight(u):
    return sum(k for k, s in u)


def modular_indices(w):
    """All (d,j,a) with v(d,j)=w, in the triangular cusp basis."""
    if w % 2 == 0:
        for d in range(12, w, 2):
            for a in range(1, dims(d)+1):
                yield d, (w-d-2)//2, a


def _validate(tag, u):
    if tag == "E":
        return u == word(u) and bool(u)
    if tag == "Z":
        return bool(u) and min(u) > 0 and u[-1] >= 2
    if tag == "F":
        return bool(u) and all(q >= 3 and q % 2 for q in u)
    if tag == "L":
        d, j, a = u
        return d % 2 == 0 and j >= 0 and 1 <= a <= dims(d)
    return False


def atom_cost(atom):
    tag, v = atom
    if tag == "E":
        return weight(v), len(v)
    if tag == "L":
        return v[0]+2*v[1]+2, 2
    return sum(v)+len(v), len(v)


def costs(m):
    c = list(map(atom_cost, m))
    return sum(x for x, y in c), sum(y for x, y in c)


def _atoms(w):
    if w >= 4:
        for r in range(1, w//4+1):
            for u in words(w, r):
                yield ("E", u)
        for v in modular_indices(w):
            yield ("L", v)
    # A convergent index v has assigned cost sum(v)+depth(v).
    if w >= 3:
        for comp in Compositions(w, min_part=2):
            v = tuple(int(i)-1 for i in comp)
            if v[-1] >= 2:
                yield ("Z", v)
            if _validate("F", v):
                yield ("F", v)


def _monomials(w, minimum=()):
    if w == 0:
        yield ()
    for v in range(3, w+1):
        for atom in _atoms(v):
            if atom >= minimum and not (atom[0] == "E" and minimum):
                for tail in _monomials(w-v, atom):
                    yield (atom,)+tail


class _Indices(UniqueRepresentation, Parent):
    """Sorted period factors with at most one Eisenstein word after shuffle."""
    def __init__(self):
        Parent.__init__(self, category=InfiniteEnumeratedSets())

    def __iter__(self):
        from itertools import count
        for w in count():
            yield from _monomials(w)

    def __contains__(self, m):
        try:
            return (m == tuple(sorted(m)) and sum(t == "E" for t, u in m) <= 1
                    and all(_validate(t, u) for t, u in m))
        except (ValueError, TypeError):
            return False

    def __call__(self, m):
        m = tuple(m)
        if m not in self:
            raise ValueError("invalid period monomial")
        return m

    def _repr_(self):
        return "Indices of level-one Eisenstein and explicit periods"


def _display(atom, tex=False):
    t, u = atom
    join = lambda parts: ",".join(map(str, parts))
    if t == "E":
        ks, ss = zip(*u)
        return (r"\Lambda" if tex else "Lambda")+"("+join(ks)+";"+join(ss)+")"
    if t == "L":
        d, j, a = u
        if tex:
            f = r"\Delta" if d == 12 else "f_{%d,%d}" % (d, a)
            return r"\mathcal L_{%s,%d}" % (f, j)
        return "L(%s)" % join((d, j) if a == 1 else u)
    if t == "F":
        return (r"\xi_{%s}" if tex else "f(%s)") % join(u)
    return (r"\xi" if tex else "xi")+"("+join(u)+")"


class MultiEisensteins(CombinatorialFreeModule):
    r"""
    Level-one periods with real, increasing-order Lambda convention.

    EXAMPLES::

        sage: from mev import *
        sage: E = MultiEisensteins(QQ)
        sage: x = E((4,1))
        sage: x*x
        2*Lambda(4,4;1,1)
        sage: E((4,2)).simplify()
        -1/288
    """
    @staticmethod
    def __classcall_private__(cls, base_ring=QQ):
        return super(MultiEisensteins, cls).__classcall__(cls, base_ring)

    def __init__(self, base_ring=QQ):
        if base_ring is not QQ:
            raise ValueError("use QQ for rational descent and reductions")
        CombinatorialFreeModule.__init__(
            self, QQ, _Indices(), category=CommutativeAlgebras(QQ).WithBasis())

    def _repr_(self):
        return "Multiple Eisenstein values of level 1 over Rational Field"

    def _repr_term(self, m):
        return "*".join(_display(a) for a in m) or "1"

    def _latex_term(self, m):
        return r"\,".join(_display(a, True) for a in m) or "1"

    def one_basis(self):
        return ()

    def _coerce_map_from_(self, source):
        # A homogeneous native numerator of weight n is mapped to its
        # level-one normalization by (2*pi)^(-n), just as in from_multizeta.
        from sage.modular.multiple_zeta import Multizetas, Multizetas_iterated
        if source is Multizetas(QQ) or source is Multizetas_iterated(QQ):
            return True
        return super()._coerce_map_from_(source)

    def _element_constructor_(self, x, *args):
        if args or isinstance(x, (tuple, list)):
            return self.eisenstein(x, *args)
        if hasattr(x, "parent"):
            p = x.parent()
            if type(p).__module__.startswith("sage.modular.multiple_zeta"):
                return self.from_multizeta(x)
            if getattr(p, "is_mev_iterated", False):
                return x.composition()
        return super()._element_constructor_(x)

    def _atom(self, tag, u):
        if not u:
            return self.one()
        if not _validate(tag, u):
            raise ValueError({"Z": "use positive indices with last index >= 2",
                              "F": "f-letters must be odd and >= 3",
                              "L": "use even d with 1 <= a <= dim S_d, j >= 0"}[tag])
        return self.monomial(((tag, u),))

    def eisenstein(self, *args):
        return self._atom("E", word(*args))

    def xi(self, *args):
        return self._atom("Z", _integers(args))

    def L(self, d, j=0, a=1):
        return self._atom("L", _integers((d, j, a)))

    def fword(self, *args):
        return self._atom("F", _integers(args))

    def from_multizeta(self, x):
        """Normalize native zetas or read a polynomial from to_multizeta()."""
        from sage.modular.multiple_zeta import Multizetas, Multizetas_iterated
        from .zetas import MultizetaFactors
        if isinstance(x,MultizetaFactors):
            return x.to_mev()
        if hasattr(x.parent(),"base_ring") and x.parent().base_ring() is Multizetas(QQ):
            from .zetas import from_multizeta_polynomial
            return from_multizeta_polynomial(x)
        if x.parent() is Multizetas_iterated(QQ):
            x = x.composition()
        if x.parent() is not Multizetas(QQ):
            raise TypeError("expected an element of Multizetas(QQ)")
        return self.sum(c*self.xi(tuple(v)) for v, c in x)

    def from_f_alphabet(self, x):
        """Specialize Sage's f2 to 1/24 and retain the ordered odd letters."""
        from sage.modular.multiple_zeta import F_algebra
        if x.parent() is not F_algebra(QQ):
            raise TypeError("expected Sage's F_algebra(QQ)")
        return self.sum(c*self.fword(tuple(u))/24**int(p) for (p,u),c in x)

    def product_on_basis(self, m, n):
        if m and n and m[0][0] == n[0][0] == "E":
            rest = tuple(sorted(m[1:]+n[1:]))
            return self._from_dict({(("E", u),)+rest: QQ(c)
                                    for u, c in shuffle(m[0][1], n[0][1]).items()})
        return self.monomial(tuple(sorted(m+n)))

    def degree_on_basis(self, m):
        return costs(m)[0]

    def _an_element_(self):
        return 2*self.eisenstein(4,1)+self.eisenstein(4,6,1,2)

    def some_elements(self):
        return (self.zero(), self.one(), self.eisenstein(4,1), self.an_element(),
                self.xi(3,5), self.L(12))

    def half_product(self, x, y):
        """Half shuffle with the first letter from the left nonempty word."""
        return self.iterated(x).half_product(self.iterated(y)).composition()

    def iterated(self, x):
        from .iterated import MEVs_iterated
        return MEVs_iterated(QQ).from_composition(self(x))

    def iterated_on_basis(self, u):
        if u and u[0][0]=="E":
            return self.iterated(self.monomial(u))
        return self.iterated(self.eisenstein(u))

    def phi(self, x):
        return self(x).phi()

    def D(self,k):
        from .operations import odd_derivative
        return lambda x: odd_derivative(x,k)

    def basis_data(self, basering, w, r=None, *, space="calM", **kw):
        """Iterate over the selected basis, as in Multizetas.basis_data."""
        if basering is not QQ:
            raise ValueError("the coefficient field is QQ")
        return iter(self.space(space,w,w//4 if r is None else r,**kw).basis())

    def basis_brown(self, w, r=None, *, space="Z"):
        """Express a basis of Z or S using Sage's Hoffman (2,3) numerators.

        These are normalized lifts. A basis element can be a combination
        of Hoffman words, with products of modular values as coefficients.
        """
        if space not in ("Z","S"):
            raise ValueError("choose Z or S for a basis with multizeta numerators")
        from .zetas import SAGE_MAX_WEIGHT
        out = []
        for x in self.basis_data(QQ,w,r,space=space):
            if any(n>SAGE_MAX_WEIGHT for labels,n in x.multizeta_coefficients()):
                raise ComparisonRequired("a Hoffman numerator exceeds Sage's basis table")
            out.append(self.sum(self.prod(self.L(*v) for v in labels)*self.from_multizeta(a)
                       for (labels,n),a in x.multizeta_coefficients(basis="brown").items()))
        return out

    def basis_filtration(self, w, r=None, reverse=False, *, space="calM", **kw):
        """A basis compatible with the coradical filtration, low degree first."""
        v = self.space(space,w,w//4 if r is None else r,**kw)
        b = [u for j in sorted(v.graded_dimensions()) for u in v.gr(j).basis()]
        if reverse:
            b.reverse()
        return b

    def algebra_generators(self, w, r=None):
        """Lifts of the indecomposables of exact weight w in the associated algebra."""
        from .spaces import Qind
        return [x for j in range(1, 1+(w//4 if r is None else r))
                for x in Qind(w,j).basis()]

    def space(self, name, w, r, **kw):
        from .spaces import Space
        return Space(name, w, r, **kw)

    def dimension(self, w, r, space="calM", **kw):
        return self.space(space, w, r, **kw).dimension()

    def hilbert_polynomial(self, w, space="calM", **kw):
        from .dimensions import hilbert_polynomial
        return hilbert_polynomial(space, w, **kw)

    hilbert_poly = hilbert_polynomial

    def hilbert_polynomials(self, w, space="calM", **kw):
        from .dimensions import hilbert_polynomials
        return hilbert_polynomials(space, w, **kw)

    def top_polynomial(self, w, space="calM", **kw):
        from .dimensions import top_polynomial
        return top_polynomial(space, w, **kw)

    def hilbert_polynomial_bounds(self, w, space="calM", **kw):
        from .dimensions import hilbert_polynomial_bounds
        return hilbert_polynomial_bounds(space, w, **kw)

    def hilbert_series(self, w, space="calM", **kw):
        from .dimensions import hilbert_series
        return hilbert_series(space, w, **kw)

    def coradical_polynomial(self, w, r, space="calM", **kw):
        return self.space(space,w,r,**kw).coradical_polynomial()

    class Element(CombinatorialFreeModule.Element):
        def numerical_approx(self, prec=None, digits=None, algorithm=None,
                             *, terms=None, split=None, **kw):
            """Approximate this expression, using bits or decimal digits."""
            from .numeric import evaluate
            return evaluate(self, prec, digits, terms=terms, algorithm=algorithm,split=split)

        n = numerical_approx

        def weight(self):
            """Maximum assigned modular cost in this expression."""
            return max((costs(m)[0] for m, c in self), default=0)

        def length(self):
            return max((costs(m)[1] for m, c in self), default=0)

        degree = weight
        depth = length

        def homogeneous_component(self, w, r=None):
            return self.parent()._from_dict({m:c for m,c in self
                    if costs(m)[0]==w and (r is None or costs(m)[1]==r)})

        def iterated(self):
            return self.parent().iterated(self)

        def half_product(self, other):
            return self.parent().half_product(self, other)

        def shuffle(self, other):
            return self*element(other)

        def dual(self):
            """Apply real S-reflection to each Eisenstein word."""
            from .iterated import dual
            return dual(self)

        def reversal(self):
            return self.iterated().reversal().composition()

        def coproduct(self):
            """Formal deconcatenation in the tensor square of the word algebra."""
            from .iterated import deconcatenate
            return deconcatenate(self)

        def antipode(self):
            return self.iterated().antipode().composition()

        def symbol(self):
            from .linear import top_symbol
            return top_symbol(self)

        def simplify(self):
            """Reduce known periods without imposing thinner cutoff spaces."""
            from .reduction import simplify
            return simplify(self)

        def simplify_dual(self):
            from .iterated import dual
            return dual(self, minimize=True)

        def simplify_full(self, basis=None, *, trace=False):
            """Reduce in a space, a list, or a function giving a basis at weight w."""
            from .spaces import calM, span
            if basis is None:
                basis = calM(self.weight(),self.length())
            elif callable(basis):
                basis = basis(self.weight())
            if not hasattr(basis, "reduction"):
                basis = span(basis)
            t = basis.reduction(self)
            return t if trace else t.result

        def is_zero_period(self):
            """Test vanishing under the available period comparison."""
            from .reduction import ambient
            return not ambient(self)

        def is_zero(self):
            """Test vanishing by reduction, with no numerical zero test."""
            return self.is_zero_period()

        def is_formally_zero(self):
            return not self.monomial_coefficients(copy=False)

        def is_identical(self, other):
            """Compare formal coefficients before taking period relations."""
            return self.monomial_coefficients()==element(other).monomial_coefficients()

        def is_equal(self, other):
            """Compare periods by rational reduction."""
            return (self-element(other)).is_zero_period()

        def _richcmp_(self, other, op):
            from sage.structure.richcmp import op_EQ, op_NE
            if op in (op_EQ,op_NE):
                same = self.is_identical(other) or self.is_equal(other)
                return same if op==op_EQ else not same
            return NotImplemented

        def __hash__(self):
            from .reduction import ambient
            z = ambient(self)
            if not z or set(z)=={()}:
                return hash(z.get((),0))
            return hash(frozenset(z.items()))

        def reduce(self, space=None, **kw):
            if space is None:
                return self.simplify()
            if isinstance(space, str):
                space = self.parent().space(space, self.weight(), self.length())
            return space.reduce(self, **kw)

        def as_multizeta(self, **kw):
            """Write this element in normalized multizetas and modular L-values."""
            from .reduction import as_multizeta
            return as_multizeta(self, **kw)

        def to_multizeta(self, *, basis=None, factored=None):
            """Return Sage multizetas with T = 1/(2*pi).

            Use a polynomial over Multizetas(QQ) within the native table,
            and MultizetaFactors above it. Set factored=True or False to
            require a particular output format.

            EXAMPLES::

                sage: from mev import xi, L, MultiZeta, from_multizeta
                sage: x = xi(3)*L(12)**2
                sage: p = x.to_multizeta()
                sage: p[3,2] == MultiZeta(3)
                True
                sage: from_multizeta(p) == x
                True
            """
            from .zetas import (multizeta_polynomial, MultizetaFactors,
                                SAGE_MAX_WEIGHT, sage_coefficients)
            if basis is not None:
                if factored:
                    raise ValueError("choose a native basis or factored output")
                return multizeta_polynomial(self.multizeta_coefficients(basis=basis))
            x = self.as_multizeta()
            high = any(sum(sum(v) for t,v in m if t=="Z")>SAGE_MAX_WEIGHT for m,c in x)
            if factored or (factored is None and high):
                return MultizetaFactors.from_explicit(x)
            if high:
                raise ComparisonRequired("the native polynomial zero test stops at zeta weight "
                                         +str(SAGE_MAX_WEIGHT))
            return multizeta_polynomial(sage_coefficients(x))

        to_sage_multizeta = to_multizeta

        def reduce_Z(self, w=None, r=None, **kw):
            from .spaces import reduce_Z
            return reduce_Z(self, w, r, **kw)

        reduce_to_basis = simplify_full

        def multizeta_coefficients(self, *, basis=None):
            """Sage MZV numerators by modular factors and power of 2*pi."""
            from .zetas import sage_coefficients, SAGE_MAX_WEIGHT
            data = sage_coefficients(self.as_multizeta())
            if basis is None:
                return data
            from sage.modular.multiple_zeta import Multizetas
            M = Multizetas(QQ)
            if basis in ("brown","hoffman"):
                basis = M.basis_brown
            elif basis=="filtration":
                basis = M.basis_filtration
            if not callable(basis):
                raise ValueError("use 'brown', 'filtration' or a Sage basis function")
            if any(key[1]>SAGE_MAX_WEIGHT for key in data):
                raise ComparisonRequired("the native Sage change of basis stops at weight "
                                         +str(SAGE_MAX_WEIGHT))
            return {key:(c.simplify_full(basis=basis) if key[1] else c)
                    for key,c in data.items()}

        def single_valued(self):
            """Apply Sage's single-valued map to the displayed MZV lift."""
            from .operations import single_valued
            return single_valued(self)

        def D(self,k):
            return self.parent().D(k)(self)

        def phi(self):
            """Normalized f-alphabet expansion of a Z expression."""
            from .zetas import phi
            from .reduction import explicit
            return phi(explicit(self))

        def phi_as_vector(self, w=None, r=None, *, space=None):
            """Coordinates in a common formal Z basis, or in the specified space."""
            from .spaces import Z
            if space is None:
                if self.is_formally_zero() and w is None and r is None:
                    from sage.all import vector
                    return vector(QQ,[])
                space = Z(self.weight() if w is None else w,
                          self.length() if r is None else r, formal=True)
            return space.coordinates(self)

        def coordinates(self, space):
            return space.coordinates(self)

        def filtration(self):
            from .reduction import filtration
            return filtration(self)


MEVs = MultipleEisensteinValues = MultiEisensteins
E = MEVs(QQ)


def MultiEisenstein(*indices):
    r"""Return the real regularized level-one multiple Eisenstein value.

    Give pairs of modular weights and critical exponents, or the weights
    followed by the exponents. Use the empty tuple for the unit.

    EXAMPLES::

        sage: from mev import MultiEisenstein, MultiEisensteins
        sage: x = MultiEisenstein((4,1),(6,2))
        sage: x == MultiEisenstein(4,6,1,2)
        True
        sage: x.parent() is MultiEisensteins(QQ)
        True
        sage: x.iterated().composition() == x
        True
    """
    return E.eisenstein(*indices)


def _from_lists(weights, exponents):
    return MultiEisenstein(*zip(weights, exponents, strict=True))


MultiEisenstein.from_lists = _from_lists
MEV = Lambda = MultipleEisensteinValue = MultiEisenstein
xi = E.xi
L = E.L
fword = E.fword


def element(x):
    if isinstance(x, (tuple, list)):
        return MEV(x)
    if hasattr(x, "parent"):
        p = x.parent()
        if p is E:
            return x
        if type(p).__module__.startswith("sage.modular.multiple_zeta"):
            return E.from_multizeta(x)
    return E(x)
