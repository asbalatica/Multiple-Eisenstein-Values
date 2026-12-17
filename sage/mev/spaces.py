"""Sage-style level-one filtered spaces and their associated quotients."""
from functools import cache, cached_property
from math import comb
from operator import index

from sage.all import QQ, ZZ, PolynomialRing, matrix

from .algebra import (E, MEV, L, xi, element, words, weight, ComparisonRequired,
                      NotInSpace)
from .linear import LinearSpan, correct_word, Echelon, add, top_symbol
from .reduction import (ambient, ambient_degree, double_basis, explicit, presentation,
                        TABLE_LIMIT, PRESENTATION_LIMIT, double_data)
from .dimensions import (profile, raw_dimension, raw_profile, indecomposable_profile,
                         hilbert_polynomial, hilbert_polynomials, hilbert_series,
                         coradical_polynomial, algebra_generators, _product_table,
                         cusp_count, cumulative_cusps, triple_ranks, lyndon)
from .bases import product_list, product_basis, top_basis, lyndon_basis, corner_rank
from .zetas import phi_dict, single_products, expand_f, reduce_multizetas
from .products import product_model, triple_presentation, degree as product_degree


def _explicit_model(x):
    return phi_dict(explicit(x))


def _ambient_generators(w, r):
    """Try all-one words first, followed by actual Lambda representatives."""
    if min(w, r) < 0:
        return
    yield from double_basis(w, min(2,r))
    for j in range(3, min(w//4,r)+1):
        yield from top_basis(w,j)
        if j == 3 and w >= 18:
            if w > TABLE_LIMIT:
                from .triples import extra_basis
                for x, v, l, c in product_basis("P",w,3):
                    if l == 3 and c == 2:
                        yield x
                for v in range(18,w+1,2):
                    yield from extra_basis(v,quotient=True)
            else:
                for v in range(18, w+1, 2):
                    for u in words(v,3):
                        if not all(s==1 for k,s in u):
                            yield MEV(u)


def _q_products(w,r,comparison=None):
    """Products of lifts of positive-length quotient bases."""
    for i in range(1,r):
        for v in range(4*i, w-4*(r-i)+1, 2):
            if (i,v) > (r-i,w-v):
                continue
            a = Q(v,i,comparison=comparison).basis()
            b = Q(w-v,r-i,comparison=comparison).basis()
            for x in a:
                for y in b:
                    yield x*y


class Space:
    """A rational space at level one. Use .quotient() to take both increments."""
    def __init__(self, name, w, r, *, comparison=None, quotient=False,
                 indecomposable=False, formal=False):
        aliases = {"Mfil":"calM", "mathcalM":"calM", "Q":"calM", "Qind":"calM",
                   "QS":"S", "QZ":"Z", "QP":"P", "QD":"D"}
        self.name = aliases.get(name,name)
        if self.name not in ("M","calM","S","Z","P","D"):
            raise ValueError("choose M, calM, Q, Qind, S, Z, P or D")
        self.w, self.r = index(w), index(r)
        self.comparison = comparison
        self.ind = bool(indecomposable or name=="Qind")
        self.is_quotient = bool(quotient or name.startswith("Q") or self.ind)
        self.formal = formal
        if self.name == "M" and self.is_quotient:
            raise ValueError("use Q(w,r) for the associated quotient of calM")
        if self.ind and self.name != "calM":
            raise ValueError("Qind refers to the full associated algebra")

    def __repr__(self):
        kind = self.name
        if self.ind:
            kind = "Qind"
        elif self.is_quotient:
            kind = "Q" if self.name=="calM" else "Q"+self.name
        return f"{kind}({self.w}, {self.r}) over QQ at level 1"

    def _at(self, w, r, quotient=False):
        return Space(self.name,w,r,comparison=self.comparison,
                     quotient=quotient,formal=self.formal)

    def quotient(self):
        return self if self.is_quotient else self._at(self.w,self.r,True)

    def indecomposables(self):
        if self.name != "calM":
            raise ValueError("use this operation on calM or Q")
        return Space("Qind",self.w,self.r,comparison=self.comparison)

    def _empty(self):
        return (min(self.w,self.r)<0 or (self.ind and self.r==0) or
                ((self.is_quotient or self.name=="M") and
                (self.w%2 or self.w<4*self.r or (not self.r and self.w!=0))))

    def _cutoffs(self):
        return 2*(self.w//2), min(self.r,self.w//4)

    def dimension(self):
        if self._empty():
            return 0
        if self.comparison is not None:
            return self._linear().dimension()
        if self.name=="M":
            return raw_dimension(self.w,self.r)
        return sum(self.graded_dimensions().values())

    dim = dimension

    def graded_dimensions(self):
        if self._empty():
            return {}
        if self.comparison is not None:
            if self.comparison.degrees is None:
                raise ComparisonRequired("supply coradical test orders to compute this filtration")
            return self._linear().graded_dimensions()
        if self.name=="M":
            return raw_profile(self.w,self.r)
        if self.ind:
            return indecomposable_profile(self.w,self.r)
        return profile(self.name,self.w,self.r,self.is_quotient)

    def top_dimension(self):
        """Dimension in coradical degree r for the requested length index."""
        if self._empty():
            return 0
        w,r = self.w,self.r
        if self.name=="M" and self.comparison is None and r>=3:
            from .subspaces import raw_top
            return len(raw_top(w,r))
        if self.name in ("calM","D","P") and self.comparison is None:
            if self.ind:
                return lyndon(w,r)-lyndon(w-2,r)
            if not r:
                return 1
            if r*4>w:
                return 0
            return comb(w//2-r-1,r-1) if self.is_quotient else comb(w//2-r,r)
        return self.graded_dimensions().get(r,0)

    def first_dimension(self):
        if self._empty():
            return 0
        if self.name in ("calM","S","Z","P","D") and not self.is_quotient and self.comparison is None:
            return sum(profile(self.name,self.w,min(self.r,2)).get(j,0) for j in (0,1))
        return sum(v for j,v in self.graded_dimensions().items() if j<=1)

    def filtration(self, axis="coradical"):
        """Cumulative ranks, indexed by coradical degree, modular weight or length."""
        if axis in ("C","coradical"):
            d = self.graded_dimensions()
            return tuple(sum(m for i,m in d.items() if i<=j) for j in range(self.r+1))
        if self.is_quotient or self.name=="M":
            raise ValueError("weight and length cutoffs are defined on a filtered space")
        if axis in ("W","weight"):
            return tuple(self._at(v,self.r).dimension() for v in range(self.w+1))
        if axis in ("R","length"):
            return tuple(self._at(self.w,j).dimension() for j in range(self.r+1))
        raise ValueError("choose coradical, weight, or length")

    def C(self, j):
        return Coradical(self,index(j),False)

    def gr(self, j):
        return Coradical(self,index(j),True)

    def _kind(self):
        if self.ind:
            return "Qind"
        if self.is_quotient:
            return "Q" if self.name=="calM" else "Q"+self.name
        return self.name

    def hilbert_polynomial(self, coradical=True, *, cumulative=False):
        """The bigraded polynomial at w, truncated at this length cutoff."""
        return hilbert_polynomial(self._kind(),self.w,self.r,coradical=coradical,
                                  comparison=self.comparison,cumulative=cumulative)

    hilbert_poly = hilbert_polynomial

    def length_polynomial(self, *, cumulative=False):
        """Set t=1 and return a univariate Sage polynomial in y."""
        return self.hilbert_polynomial(coradical=False,cumulative=cumulative)

    def top_polynomial(self, *, cumulative=False):
        """Length polynomial of the highest coradical grades only."""
        from .dimensions import top_polynomial
        return top_polynomial(self._kind(),self.w,self.r,
                              comparison=self.comparison,cumulative=cumulative)

    def hilbert_polynomial_bounds(self, *, cumulative=False):
        """Lower and upper bounds for each length coefficient."""
        from .dimensions import hilbert_polynomial_bounds
        return hilbert_polynomial_bounds(self._kind(),self.w,self.r,
                                         comparison=self.comparison,cumulative=cumulative)

    def coradical_polynomial(self):
        """Coradical ranks on this space. Evaluation at t=1 gives its dimension."""
        return coradical_polynomial(self)

    def hilbert_series(self,**kw):
        """Truncated weight, length and coradical series."""
        return hilbert_series(self._kind(),self.w,self.r,comparison=self.comparison,**kw)

    def hilbert_polynomials(self,**kw):
        """Polynomials for the separate weight indices up to this cutoff."""
        return hilbert_polynomials(self._kind(),self.w,self.r,comparison=self.comparison,**kw)

    def weight_series(self,j=None,*,cumulative=False):
        """The fixed-length rational formula in half-weight where available."""
        from .hilbert import weight_series
        if self.comparison is not None:
            raise ValueError("a finite comparison does not determine an infinite series")
        return weight_series(self._kind(),self.r,j,cumulative=cumulative)

    def hilbert_quasipolynomial(self,j=None,*,cumulative=False):
        from .hilbert import HilbertQuasipolynomial
        return HilbertQuasipolynomial(self.weight_series(j,cumulative=cumulative))

    def bounds(self):
        """Return (lower,upper), preserving the comparison assumptions of the paper."""
        try:
            n = self.dimension()
            return n,n
        except ComparisonRequired:
            pass
        w,r = self._cutoffs()
        def count(v,l):
            return sum(_word_count(u,j) for u in range(0,v+1,2)
                       for j in range(min(l,u//4)+1))
        if self.is_quotient:
            lower = 0
            if self.name=="calM":
                lower = self.top_dimension()
                if w==4*r+6:
                    lower += self.gr(r-1).dim()
            upper = _word_count(w,r)
            if self.name=="calM":
                from .hilbert import analytic_upper
                upper = min(upper,analytic_upper(w,r)-calM(w,r-1).bounds()[0]
                            -calM(w-2,r).top_dimension())
            return lower,upper
        if self.name == "M":
            if w==20 and 3<=r<=5:
                from .subspaces import raw20
                b,upper = raw20(r)
                return b.dim(),upper
            # Use actual double lifts in P, and pad products of shorter
            # length with rational, nonzero even moments.
            lower = sum(d for (v,l,j),d in _product_table("P",w,r).items()
                        if (v,l)==(w,r) or (l<r and v+4*(r-l)<=w))
            upper = min(_word_count(w,r),calM(w,r).bounds()[1])
            if _word_count(w,r)<=50000:
                from .subspaces import known_raw
                lower = max(lower,known_raw(w,r).dim())
                # Of the full rectangle's top symbols, only these exact
                # Mellin words survive restriction to the raw span.
                upper = min(upper,calM(w,r).bounds()[1]-calM(w,r).top_dimension()
                            +self.top_dimension())
            return lower,upper
        if self.name == "Z":
            upper = sum(_product_table("Z",w,r).values())
            upper -= sum(corner_rank(w,i) for i in range(3,r+1))
            from .subspaces import known_z
            return known_z(w,r,True).dimension(),upper
        lower = P(w,r).dimension()
        if self.name in ("calM","D") and r>=3:
            lower += self._at(w,3).dimension()-P(w,3).dimension()
        if self.name=="calM":
            from .subspaces import walk_bound
            lower=max(lower,walk_bound(w,r))
            if r==4 and w==22:
                lower=max(lower,calM(w,3).dim()+self.top_dimension()+Q(w,4).gr(3).dim())
            if r==5 and w==22:
                lower=max(lower,calM(w,4).bounds()[0]+self.top_dimension())
        from .hilbert import analytic_upper
        return lower, min(count(w,r),analytic_upper(w,r))

    def known_subspace(self):
        """Certified span when the full rectangle still needs a comparison."""
        if self.is_quotient or self.comparison is not None:
            return self._linear()
        if self.name=="M" and self.w==20 and 3<=self.r<=5:
            from .subspaces import raw20
            return raw20(self.r)[0]
        if self.name=="M" and self.w>20 and self.r>=3 and not self._empty():
            from .subspaces import known_raw
            return known_raw(self.w,self.r)
        if self.name=="Z":
            from .subspaces import known_z
            return known_z(*self._cutoffs(),self.formal)
        if self.name in ("calM","D"):
            try:
                return self._linear()
            except ComparisonRequired:
                return P(self.w,self.r)._linear()
        return self._linear()

    def _generators(self):
        if self._empty():
            return ()
        if self.comparison is not None:
            return self.comparison.subspace(self.name,self.w,self.r)
        w,r = self._cutoffs()
        if self.name=="M":
            return map(MEV, words(w,r))
        if self.name=="calM":
            profile("calM",w,r)
            return _ambient_generators(w,r)
        if self.name=="Z" and w in (22,24) and r>=4:
            from .subspaces import known_z
            return known_z(w,r,self.formal).basis()
        if self.name=="D":
            profile("D",w,r)
            vals = product_list("P",w,r)
            if r>=3 and w>=20:
                from .triples import extra_basis
                for v in range(20,w+1,2):
                    vals += extra_basis(v,saturated=True,quotient=True)
            return vals
        return product_list(self.name,w,r,formal=self.formal)

    def _denominator(self):
        if self.is_quotient and not self._empty():
            yield from self._at(self.w-1,self.r).basis()
            yield from self._at(self.w,self.r-1).basis()
            if self.ind:
                yield from _q_products(self.w,self.r,self.comparison)

    @cached_property
    def _reducer(self):
        if self.name=="M" and self.w==20 and 3<=self.r<=5 and self.comparison is None:
            from .subspaces import raw20
            b,upper = raw20(self.r)
            if upper!=b.dim():
                raise ComparisonRequired(f"the exact span {self} has dimension between "
                                         f"{b.dim()} and {upper}. Use .known_subspace() "
                                         "or supply an additional comparison.")
            return b
        gens = self._generators()
        den = self._denominator()
        if self.comparison is not None:
            return self.comparison.span(gens,den)
        if self.name in ("Z","S"):
            model, degree = _explicit_model, ambient_degree
            method = "level-one identities and Sage multizeta reduction"
        elif self.name in ("P","D") and self.w<=TABLE_LIMIT:
            model, degree = ambient, ambient_degree
            method = "rational level-one comparison"
        elif self.name=="P":
            model, degree = product_model, product_degree
            method = "shuffle and rational single/double reduction"
        elif self.name in ("calM","D") and self._cutoffs()[0]==20 and self.r>=3:
            model,degree = presentation,ambient_degree
            method = "endpoint identities in the weight-20 presentation"
        elif self.name in ("calM","D") and self._cutoffs()[0]>PRESENTATION_LIMIT and self.r==3:
            model,degree = triple_presentation,product_degree
            method = "symbol-corrected triple representatives and shuffle"
        else:
            model, degree = ambient, ambient_degree
            method = "rational level-one comparison"
        result = LinearSpan(gens,model,degree,den,method=method)
        if self.name!="M":
            d = self.graded_dimensions()
            if result.graded_dimensions()!=d:
                raise ArithmeticError(f"comparison mismatch in {self}: {result.graded_dimensions()} versus {d}")
        return result

    def _linear(self):
        return self._reducer

    @cached_property
    def _word_span(self):
        from .word_basis import select
        return select(self)

    def word_basis(self):
        """Choose a basis made of single Eisenstein words when available."""
        if (self.name=="calM" and self.is_quotient and self.r>0
                and 0<=self.w-4*self.r<=6 and not self.w%2):
            b = self.edge_basis()
            if self.dimension()==len(b):
                return b
        return self._word_span.basis()

    def edge_basis(self):
        """Representatives of Q modulo C_(r-2) at the first four weights."""
        from .word_basis import edge_basis
        if self.name!="calM" or not self.is_quotient or self.r<1:
            raise ValueError("edge bases apply to Q or Qind of positive length")
        return edge_basis(self.w,self.r,indecomposable=self.ind)

    def reduce_to_words(self,x,*,trace=False):
        b = self.word_basis()
        if len(b)==len(self._word_span.basis()) and all(
                x.is_identical(y) for x,y in zip(b,self._word_span.basis())):
            z = self._word_span.reduction(x)
        else:
            a = self._linear()
            z = LinearSpan(b,a.model,a.degree,a.denominator(),method=a.method).reduction(x)
        return z if trace else z.result

    def basis(self, *, formal=None):
        """Return an ordered tuple of representatives in the real convention."""
        if self._empty():
            return ()
        if formal is not None and bool(formal)!=self.formal:
            return Space(self.name,self.w,self.r,quotient=self.is_quotient,
                         indecomposable=self.ind,comparison=self.comparison,
                         formal=bool(formal)).basis()
        if self.comparison is None:
            w,r = self._cutoffs()
            if self.name=="Z" and w in (22,24) and r>=4:
                return self._linear().basis()
            if self.name in ("S","P","Z") and not (self.name=="Z" and r==3 and self.is_quotient):
                return product_list(self.name,w,r,formal=self.formal,quotient=self.is_quotient)
            if self.name=="calM" and not self.is_quotient:
                if r<=2:
                    return double_basis(w,r)
                if w>TABLE_LIMIT:
                    return tuple(self._generators())
            if self.name=="D" and not self.is_quotient:
                return tuple(self._generators())
        return self._linear().basis()

    def reduction(self, x):
        """Return coordinates, a trace of pivots, and the lower terms."""
        if (self.name=="Z" and not self.is_quotient and self.comparison is None
                and self.w>=26 and self.r>3):
            return self.known_subspace().reduction(element(x))
        return self._linear().reduction(element(x))

    def coordinates(self, x):
        return self.reduction(x).coordinates

    def reduce(self, x, *, trace=False, output="mev",basis=None):
        if output!="mev" or basis is not None:
            if output not in ("sage","coefficients"):
                raise ValueError("use output='sage' or 'coefficients' for native multizetas")
            if trace:
                raise ValueError("request the trace separately and convert its result")
            value = self.reduce(x)
            return (value.to_multizeta(basis=basis) if output=="sage" else
                    value.multizeta_coefficients(basis=basis))
        if (self.name in ("S","Z") and not self.is_quotient and not self.formal
                and not trace and self.comparison is None and not self._empty()):
            row = _explicit_model(element(x))
            value = single_products(row,self.w,self.r)
            if value is not None:
                return value
            if self.name=="S":
                raise NotInSpace("the f-coordinates are not symmetric within the S cutoffs")
        answer = self.reduction(x)
        return answer if trace else answer.result

    def matrix(self, xs):
        return self._linear().matrix(xs)

    def relations(self, xs):
        return self._linear().relations(xs)

    def numerical_values(self, prec=None, digits=None, **kw):
        return tuple(x.n(prec=prec,digits=digits,**kw) for x in self.basis())

    def guess_reduction(self,x,**kw):
        """Experimental LLL relation with an independent numerical check."""
        from .recognition import guess_reduction
        if self.is_quotient:
            raise ValueError("use actual periods in the filtered space for numerical fitting")
        return guess_reduction(x,self.basis(),**kw)

    def __contains__(self,x):
        try:
            self.reduction(x)
            return True
        except NotInSpace:
            return False


class Coradical:
    """An induced C_j subspace or its associated quotient."""
    def __init__(self, space, j, graded):
        self.space,self.j,self.graded = space,j,graded

    def __repr__(self):
        return ("gr" if self.graded else "C")+f"_{self.j}({self.space})"

    def dimension(self):
        v,j = self.space,self.j
        if j<0 or v._empty() or (self.graded and j>v.r):
            return 0
        if j==v.r and self.graded:
            return v.top_dimension()
        if v.name!="M" and v.comparison is None:
            if not v.is_quotient and j<=1:
                if not j:
                    return 1
                return v.first_dimension()-int(self.graded)
            if v.is_quotient and (j==0 or (j==1 and v.r>2)):
                return int(v.r==0 and v.w==0)
            if self._edge():
                if j==v.r-1:
                    return len(v.edge_basis())-v.top_dimension()
                if j==v.r-2 and v.w<=4*v.r+2:
                    return 0
        d=v.graded_dimensions()
        return d.get(self.j,0) if self.graded else sum(v for h,v in d.items() if h<=self.j)

    dim=dimension

    def _edge(self):
        v = self.space
        return (v.name=="calM" and v.is_quotient and self.graded and v.r>0
                and v.comparison is None and 0<=v.w-4*v.r<=6)

    def basis(self):
        v=self.space
        if self.j<0 or v._empty() or (self.graded and self.j>v.r):
            return ()
        if self.graded and self.j==v.r and v.name=="M" and v.comparison is None:
            from .subspaces import raw_top
            return raw_top(v.w,v.r)
        if self.graded and self.j==v.r and v.name=="calM" and v.comparison is None:
            return (lyndon_basis if v.ind else top_basis)(v.w,v.r,v.is_quotient)
        if self._edge() and self.j==v.r-1:
            from .word_basis import edge_words
            words = edge_words(v.r,(v.w-4*v.r)//2,v.ind)
            return tuple(correct_word(u) for i,u in enumerate(words) if i>=v.top_dimension())
        if self._edge() and self.j==v.r-2 and v.w<=4*v.r+2:
            return ()
        if v.comparison is None and v.name!="M" and self.j<=1:
            if not v.is_quotient:
                base = S if v.name in ("S","Z") else P
                return base(v.w,min(v.r,2))._linear().coradical_basis(self.j,self.graded)
            if v.r>2:
                return ()
        return v._linear().coradical_basis(self.j,self.graded)

    @cached_property
    def _reducer(self):
        v = self.space
        if (v.comparison is None and self.graded and self.j==v.r and
                v.name in ("M","calM") and not v._empty() and v.r>0):
            return _symbol_span(v,self.basis())
        if (v.comparison is None and v.name!="M" and not v.is_quotient
                and self.j<=1 and not v._empty()):
            base = S if v.name in ("S","Z") else P
            a = base(v.w,min(v.r,2))._linear()
            den = a.coradical_basis(self.j-1) if self.graded else ()
            return LinearSpan(self.basis(),a.model,a.degree,den,method=a.method)
        v = self.space._linear()
        den = v.denominator()
        if self.graded:
            den += v.coradical_basis(self.j-1)
        return LinearSpan(self.basis(),v.model,v.degree,den,method=v.method)

    def reduction(self,x):
        return self._reducer.reduction(x)

    def reduce(self,x,*,trace=False):
        return self._reducer.reduce(x,trace=trace)

    def coordinates(self,x):
        return self._reducer.coordinates(x)

    def __contains__(self,x):
        return x in self._reducer


def _symbol_span(v,basis):
    """Work directly in the full-length symbol, even at unsolved cutoffs."""
    def model(x):
        x = element(x)
        if v.name=="M" and (not x.homogeneous_component(v.w,v.r).is_identical(x) or
                            any(tag!="E" for m,c in x for tag,u in m)):
            x = v._linear().reduction(x).result
        elif x.length()>v.r or x.weight()>v.w:
            # First try to certify membership through exact lower reductions.
            x = v._linear().reduction(x).result
        if x.length()<v.r:
            return {}
        return {a:c for a,c in top_symbol(x).items()
                if not v.is_quotient or sum(a)+len(a)==v.w}
    def products():
        if v.ind:
            for i in range(1,v.r//2+1):
                for w in range(4*i,v.w-4*(v.r-i)+1,2):
                    for a in top_basis(w,i,True):
                        for b in top_basis(v.w-w,v.r-i,True):
                            yield a*b
    class SymbolSpan(LinearSpan):
        def vanishes(self,x):
            rem,coeff = self.reducer.clear(self.model(x))
            return not rem and all(i<self.cut for i in coeff)

        def reduction(self,x):
            z = super().reduction(x)
            z.lower = z.source-z.result
            z._lower_test = self.vanishes
            return z
    return SymbolSpan(basis,model,len,products(),method="top symbol modulo lower filtration")


@cache
def _word_count(w,r):
    if r==0:
        return int(w==0)
    return sum((k-1)*_word_count(w-k,r-1) for k in range(4,w-4*(r-1)+1,2))


def span(xs, *, comparison=None):
    """Span of an arbitrary list of values with QQ coordinates and relations."""
    if comparison is not None:
        return comparison.span(xs)
    return LinearSpan(xs,ambient,ambient_degree,method="rational level-one comparison")


def _factory(name):
    def construct(w,r,**kw):
        return Space(name,w,r,**kw)
    construct.__name__ = name
    construct.__doc__ = "Construct the level-one space "+name+"(w,r)."
    return construct


M, calM, Q, Qind, S, Z, P, D, QS, QZ, QP, QD = map(
    _factory, ("M","calM","Q","Qind","S","Z","P","D","QS","QZ","QP","QD"))
Mfil = calM


def dimension(name,w,r,**kw):
    return Space(name,w,r,**kw).dimension()


def basis(name,w,r,**kw):
    return Space(name,w,r,**kw).basis()


def reduce_to_basis(x,name,w,r,**kw):
    return Space(name,w,r,**kw).reduce(x)


def reduce_Z(x,w=None,r=None,*,trace=False,comparison=None,output="mev",basis=None):
    """Reduce to ordinary normalized multizetas times modular L-values."""
    if w is None and r is None:
        if trace:
            raise ValueError("supply both cutoffs for a basis trace")
        x = element(x)
        if output=="sage":
            return x.to_multizeta(basis=basis)
        if output=="coefficients":
            return x.multizeta_coefficients(basis=basis)
        if output!="mev" or basis is not None:
            raise ValueError("use output='sage' or 'coefficients' for native multizetas")
        return x.as_multizeta()
    if w is None or r is None:
        raise ValueError("supply both cutoffs or neither")
    return Z(w,r,comparison=comparison).reduce(x,trace=trace,output=output,basis=basis)
