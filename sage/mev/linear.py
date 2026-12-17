"""Sparse filtered elimination. All pivots and coordinate operations are over QQ."""
from collections import Counter
from dataclasses import dataclass
from math import prod
from typing import NamedTuple
from sage.all import QQ, vector, matrix

from .algebra import E, MEV, element, costs, ComparisonRequired, NotInSpace
from ._kernels.common import symbol, gamma, shuffle


def add(row, other, factor=1):
    if factor:
        for j, b in other.items():
            c = row.get(j, 0)+factor*b
            if c:
                row[j] = c
            else:
                row.pop(j, None)
    return row


def times(row, c):
    return {j: x*c for j, x in row.items() if x*c}


def word_symbol(u):
    """Highest symbol in real xi coordinates. Include the phase converting P to Lambda."""
    p = sum(s for k, s in u)
    return {a: QQ(b)*(-1)**((p+sum(a))//2) for a, b in symbol(u).items()}


def top_symbol(expr):
    """Top length part in real f-words. Shorter summands do not contribute."""
    from .zetas import phi_dict
    x = element(expr)
    top = x.length()
    out = {}
    for m, c in x:
        if costs(m)[1]!=top or any(t=="L" for t,v in m):
            continue
        u,tail = (m[0][1],m[1:]) if m and m[0][0]=="E" else ((),m)
        sym = word_symbol(u) if u else {():QQ.one()}
        for v,b in phi_dict(E.monomial(tail)).items():
            a = v[0][1] if v else ()
            if len(a)+len(u)!=top:
                continue
            for s,d in sym.items():
                add(out,shuffle(s,a),b*c*d)
    return out


def correct_word(u):
    """Remove the full length symbol in the all-one basis."""
    x = MEV(u)
    for a, c in word_symbol(u).items():
        y = tuple((q+1, 1) for q in a)
        x -= c/word_symbol(y)[a]*MEV(y)
    return x


def combine(basis, coeffs):
    return E.sum(c*basis[i] for i, c in coeffs.items() if c)


class Pivot(NamedTuple):
    index: int
    column: object
    multiplier: object


class Echelon:
    """Select independent generators while retaining a map to the input rows."""
    def __init__(self, degree=lambda k: 0):
        self.degree = degree
        self.pivots = {}

    def clear(self, row, log=None):
        x = {k: QQ(v) for k, v in row.items() if v}
        coeffs,rem = {},{}
        while x:
            key = max(x, key=lambda k: (self.degree(k), k))
            if key not in self.pivots:
                rem[key] = x.pop(key)
                continue
            b, indices, i = self.pivots[key]
            d = x[key]
            add(x, b, -d)
            add(coeffs, indices, d)
            if log is not None:
                log.append(Pivot(i, key, d))
        return rem, coeffs

    def insert(self, row, i):
        x, a = self.clear(row)
        if not x:
            return False, a
        k = max(x, key=lambda j: (self.degree(j), j))
        c = QQ.one()/x[k]
        rep = times(a, -c)
        rep[i] = c
        self.pivots[k] = (times(x, c), rep, i)
        return True, {i: QQ.one()}

    def __len__(self):
        return len(self.pivots)


@dataclass
class Reduction:
    """Record the source, a coordinate vector and the discarded lower terms."""
    source: object
    basis: tuple
    coordinates: object
    lower: object
    steps: tuple
    method: str
    _model: object
    _lower_test: object = None

    @property
    def result(self):
        return combine(self.basis, self.coordinates.dict())

    def verify(self):
        """Verify the full identity, including a quotient's denominator."""
        if self._lower_test is not None and not self._lower_test(self.lower):
            return False
        z = self._model(self.source)
        add(z, self._model(self.result), -1)
        add(z, self._model(self.lower), -1)
        return not z

    def residual(self, digits=50, *, algorithm=None):
        return (self.source-self.result-self.lower).n(digits=digits,algorithm=algorithm)

    def terms(self):
        """Nonzero pairs (coefficient, basis representative), in pivot order."""
        return tuple((c,self.basis[i]) for i,c in sorted(self.coordinates.dict().items()))

    def __repr__(self):
        text = f"{self.source} = {self.result}"
        if not self.lower.is_formally_zero():
            text += f" + ({self.lower})"
        return text+"  ["+self.method+"]"

    def explain(self):
        lines = [str(self), "Elimination"]
        for i, key, a in self.steps:
            lines.append(f"  subtract {a} times normalized row {i} at {key}")
        return "\n".join(lines)


class LinearSpan:
    """Filtered subquotient of an explicit rational comparison space."""
    def __init__(self, generators, model, degree, denominator=(), *, method="QQ"):
        self.model = model
        self.degree = degree
        self.method = method
        self.reducer = Echelon(degree)
        self._list = []
        self._symbols = None
        for x in denominator:
            self.append(x)
        self.cut = len(self._list)
        for x in generators:
            self.append(x)

    def append(self, x):
        x = element(x)
        row = self.model(x)
        self._check_symbols(row, inserting=True)
        independent, coeff = self.reducer.insert(row, len(self._list))
        if independent:
            self._list.append(x)
        return independent

    def _check_symbols(self,row,*,inserting=False):
        # At high weight a Lyndon MEV and a Tate word may have the same
        # symbol. Independence requires a joint test, even if the two
        # expressions were individually nonzero.
        from .reduction import ambient, leading_row
        if self.model is not ambient:
            return
        if self._symbols is None:
            if not any(t=="T" for m in row for t,u in m):
                return
            self._symbols = Echelon(self.degree)
            for base,_,i in self.reducer.pivots.values():
                self._symbols.insert(leading_row(base),i)
        rem = self.reducer.clear(row)[0] if inserting else row
        if not rem:
            return
        symbol = leading_row(rem)
        if not self._symbols.clear(symbol)[0]:
            raise ComparisonRequired("the symbols of ordered MEVs and explicit periods "
                                     "overlap. Supply their joint comparison.")
        if inserting:
            self._symbols.insert(symbol,len(self._list))

    def basis(self):
        return tuple(self._list[self.cut:])

    def denominator(self):
        return tuple(self._list[:self.cut])

    def dimension(self):
        return len(self._list)-self.cut

    dim = dimension

    def coradical_polynomial(self):
        from .dimensions import coradical_polynomial
        return coradical_polynomial(self)

    def graded_dimensions(self):
        return dict(sorted(Counter(self.degree(k) for k, (_, _, i) in
                        self.reducer.pivots.items() if i >= self.cut).items()))

    def coradical_basis(self, h, graded=False):
        # Use the normalized rows, which have no entries above their pivot.
        return tuple(combine(self._list, a)
                     for k, (_, a, i) in self.reducer.pivots.items()
                     if i >= self.cut and (self.degree(k) == h if graded
                                           else self.degree(k) <= h))

    def reduction(self, x):
        x = element(x)
        steps = []
        rem, v = self.reducer.clear(self.model(x), steps)
        if rem:
            self._check_symbols(rem)
            from .reduction import presentation
            from .products import triple_presentation
            if self.model in (presentation,triple_presentation):
                raise ComparisonRequired("the partial comparison did not reduce this row")
            key = next(iter(rem))
            raise NotInSpace(f"nonzero remainder at {key} with coefficient {rem[key]}")
        lower = {i: c for i, c in v.items() if i < self.cut}
        coeff = {i-self.cut: c for i, c in v.items() if i >= self.cut}
        return Reduction(x, self.basis(), vector(QQ, self.dimension(), coeff),
                         combine(self._list, lower), tuple(steps), self.method, self.model)

    def coordinates(self, x):
        return self.reduction(x).coordinates

    def reduce(self, x, *, trace=False):
        z = self.reduction(x)
        return z if trace else z.result

    def matrix(self, xs):
        xs = list(xs)
        return matrix(QQ,len(xs),self.dimension(),
                      {(i,j):c for i,x in enumerate(xs) for j,c in self.coordinates(x).dict().items()})

    def relations(self, xs):
        """Rows annihilating the given list, modulo the denominator."""
        return self.matrix(xs).left_kernel().basis_matrix()

    def __contains__(self, x):
        try:
            self.coordinates(x)
            return True
        except NotInSpace:
            return False
