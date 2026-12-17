"""Finite joint comparison matrices. Columns are periods, rows are tests."""
from operator import index

from sage.all import QQ, matrix

from .algebra import E, MEV, element, ComparisonRequired, words
from .linear import Echelon, LinearSpan, combine, add


def _rational_matrix(data):
    A = matrix(data)
    if not A.base_ring().is_exact() or A.base_ring().characteristic()!=0:
        raise TypeError("comparison matrices require exact rational entries")
    return matrix(QQ, A)


class Comparison:
    """Rational joint comparison for arbitrary lists and cutoffs.

    Pass J with one column per entry of labels. degrees[i] is the coradical
    test order of row i. A (normalized) rational expression such as xi(3,5)
    can be a label. Supply candidates={'Z': [...], 'S': [...], 'D': [...]}
    when these lists generate the desired ambient algebras for the cutoffs.
    """
    def __init__(self, labels, J, degrees=None, *, candidates=None,
                 description="supplied joint comparison"):
        self.labels = tuple(map(element, labels))
        A = _rational_matrix(J)
        if A.ncols() != len(self.labels):
            raise ValueError("give one column for each label")
        self.matrix = A
        self.matrix.set_immutable()
        self.description = description
        self.degrees = None if degrees is None else tuple(map(index, degrees))
        if self.degrees is not None and (len(self.degrees) != A.nrows()
                                        or any(i < 0 for i in self.degrees)):
            raise ValueError("give one nonnegative order per comparison row")
        self.candidates = {k: tuple(map(element, v)) for k,v in (candidates or {}).items()}
        self._lookup = Echelon()
        self._values = []
        for x, a in zip(self.labels, A.columns()):
            ok, v = self._lookup.insert(x.monomial_coefficients(), len(self._values))
            if ok:
                self._values.append(a.dict())
            elif self._image(v) != a.dict():
                raise ValueError(f"inconsistent comparison columns at {x}")

    @classmethod
    def from_periods(cls, labels, **kw):
        """Make a joint rational comparison from the built-in reductions.

        All labels, including any explicit candidates, must already have
        independent comparison coordinates in the installed model.
        """
        from .reduction import ambient, ambient_degree
        labels = tuple(map(element,labels))
        LinearSpan(labels,ambient,ambient_degree)
        columns = [ambient(x) for x in labels]
        keys = sorted({k for b in columns for k in b},key=lambda k:(ambient_degree(k),k))
        pos = {k:i for i,k in enumerate(keys)}
        J = matrix(QQ,len(keys),len(labels),
                   {(pos[k],j):c for j,b in enumerate(columns) for k,c in b.items()})
        kw.setdefault("description","level-one comparison on the supplied periods")
        obj = cls(labels,J,[ambient_degree(k) for k in keys],**kw)
        obj.row_labels = tuple(keys)
        return obj

    @classmethod
    def from_relations(cls, labels, relations, **kw):
        """Take a complete relation matrix with one column per label.

        Its rows must generate all relations for this to calculate the
        period dimension. Otherwise the result is a presentation and gives
        only upper ranks for spans. A relation matrix alone carries no
        coradical filtration.
        """
        labels = tuple(labels)
        R = _rational_matrix(relations)
        if R.ncols()!=len(labels):
            raise ValueError("the relation matrix must have one column per period")
        kw.setdefault("description","quotient by supplied rational relations")
        return cls(labels,R.right_kernel_matrix(),**kw)

    @classmethod
    def from_tests(cls, labels, tests, **kw):
        """tests[j] spans the tests of orders >= j. The row spaces must descend."""
        labels = tuple(labels)
        rows, degrees, pivots = [], [], Echelon()
        for j, A in reversed(list(enumerate(tests))):
            A = _rational_matrix(A)
            if A.ncols() != len(labels):
                raise ValueError("a test matrix has the wrong number of columns")
            for row in A.rows():
                if pivots.insert(row.dict(), len(rows))[0]:
                    rows.append(row)
                    degrees.append(j)
            if A.rank() != len(rows):
                raise ValueError("test spaces are not nested")
        return cls(labels, matrix(QQ, len(rows), len(labels), rows), degrees, **kw)

    @classmethod
    def from_operators(cls, labels, conjugation, frobenius, unit=0, **kw):
        """Section 16 on the supplied rational evaluation columns.

        The two matrices act on the left. The row indexed by unit is fixed.
        This constructor does not infer the arithmetic action from periods.
        """
        import sympy as sp
        from ._kernels.twoops import analyse
        labels = tuple(labels)
        c, f = map(_rational_matrix, (conjugation, frobenius))
        n = len(labels)
        if any(m.dimensions() != (n,n) for m in (c,f)):
            raise ValueError("operators must be square of size len(labels)")
        if not 0 <= unit < n:
            raise ValueError("invalid unit position")
        try:
            b, stats = analyse(sp.Matrix(c.rows()), sp.Matrix(f.rows()), int(unit))
        except (AssertionError, ValueError) as exc:
            raise ValueError("invalid involution, Frobenius, or normalized fixed line") from exc
        def data(a):
            return matrix(QQ, a.cols, a.rows, [QQ(str(x)) for x in a.T])
        obj = cls.from_tests(labels, [data(a) for a in b],
                             description="two-operator comparison", **kw)
        obj.operator_statistics = stats
        return obj

    @classmethod
    def with_expansions(cls, labels, J, degrees, explicit, V, **kw):
        """Adjoin explicit expressions whose MEV expansions are columns of V."""
        labels = tuple(labels)
        explicit = tuple(map(element, explicit))
        J, V = _rational_matrix(J), _rational_matrix(V)
        if V.dimensions() != (len(labels),len(explicit)):
            raise ValueError("V must have the MEV rows and explicit columns")
        return cls(labels+explicit, J.augment(J*V), degrees,
                   candidates={"Z":explicit}, **kw)

    def _image(self, a):
        v = {}
        for i, c in a.items():
            add(v, self._values[i], c)
        return v

    def __call__(self, x):
        x = element(x)
        rem, a = self._lookup.clear(x.monomial_coefficients())
        if rem:
            raise ComparisonRequired("missing joint comparison column for "+str(E.monomial(next(iter(rem)))))
        return self._image(a)

    def degree(self, i):
        return self.degrees[i] if self.degrees is not None else 0

    def span(self, xs, denominator=()):
        return LinearSpan(xs, self, self.degree, denominator, method=self.description)

    def intersection(self, left, right, *, side="right"):
        """Basis of the intersection, lifted to one of the two input lists."""
        if side not in ("left", "right"):
            raise ValueError("choose side='left' or 'right'")
        A, B = self.span(left).basis(), self.span(right).basis()
        if not A or not B:
            return ()
        m = self.matrix.nrows()
        rows = matrix(QQ, len(A)+len(B), m,
                      {(i,j): c for i,x in enumerate(A+B) for j,c in self(x).items()})
        out = []
        for z in rows.left_kernel().basis():
            if side == "left":
                out.append(combine(A, z[:len(A)].dict()))
            else:
                out.append(-combine(B, z[len(A):].dict()))
        return tuple(out)

    def subspace(self, name, w, r):
        from .bases import product_list, product_basis
        if min(w, r) < 0:
            return ()
        if name == "M":
            return tuple(map(MEV, words(w,r)))
        if name == "calM":
            return tuple(map(MEV, words(w,r,True)))
        if name == "P":
            return product_list(name,w,r)
        if name in self.candidates:
            explicit = (E.one(),)+self.candidates[name]
        elif name == "S":
            return product_list(name,w,r)
        elif name == "Z":
            explicit = tuple(x for x, _, _, _ in product_basis("Z",w,r,unrestricted=True))
        else:
            raise ComparisonRequired(f"supply candidates for {name}")
        return self.intersection(self.subspace("calM",w,r), explicit)

    def space(self, name, w, r):
        from .spaces import Space
        return Space(name, w, r, comparison=self)
