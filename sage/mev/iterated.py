"""Real iterated moments and word operations.

In the iterated version a letter (k,j) denotes G_k(it) t^j dt.
The corresponding Mellin parameter is s = j+1. Deconcatenation and
half shuffle are operations on formal words before period relations.
"""
from itertools import count
from operator import index

from sage.all import (QQ, CombinatorialFreeModule, CommutativeAlgebras,
                      Parent, UniqueRepresentation, tensor)
from sage.categories.infinite_enumerated_sets import InfiniteEnumeratedSets

from .algebra import E, word, words, weight
from ._kernels.common import shuffle


def composition_to_iterated(u, reverse=False):
    v = tuple((k,s-1) for k,s in word(u))
    return v[::-1] if reverse else v


def iterated_to_composition(u, reverse=False):
    v = word(tuple((index(k),index(j)+1) for k,j in u))
    return v[::-1] if reverse else v


def dual_word(u):
    """The reflected index. The real relation has sign (-1)^(weight/2)."""
    return tuple((k,k-s) for k,s in word(u)[::-1])


dual_composition = dual_word


def minimize_term(u,cf=1):
    """Lexicographically smaller critical word and its reflected coefficient."""
    u = word(u)
    v = dual_word(u)
    sign = (-1)**(weight(u)//2)
    if u==v and sign==-1:
        return u,QQ.zero()
    return (v,sign*QQ(cf)) if v<u else (u,QQ(cf))


def dual(x, minimize=False):
    z = E.zero()
    for m,c in x:
        if m and m[0][0]=="E":
            u = m[0][1]
            v = dual_word(u)
            sign = (-1)**(weight(u)//2)
            if minimize and u==v and sign==-1:
                continue
            if not minimize or v<u:
                m,c = (("E",v),)+m[1:],c*sign
        z += c*E.monomial(m)
    return z


def _pure(m):
    if not m:
        return ()
    if len(m)!=1 or m[0][0]!="E":
        raise ValueError("the word operation requires a sum of Eisenstein words")
    return m[0][1]


def _label(u):
    return (("E",u),) if u else ()


def deconcatenate(x):
    T = tensor([x.parent(),x.parent()])
    if getattr(x.parent(),"is_mev_iterated",False):
        terms = ((u,c) for u,c in x)
        label = tuple
    else:
        terms = ((_pure(m),c) for m,c in x)
        label = _label
    return T.sum_of_terms((((label(u[:i]),label(u[i:])),c)
                           for u,c in terms for i in range(len(u)+1)))


class _Moments(UniqueRepresentation, Parent):
    def __init__(self):
        Parent.__init__(self,category=InfiniteEnumeratedSets())

    def __contains__(self, u):
        try:
            return isinstance(u,tuple) and composition_to_iterated(iterated_to_composition(u))==u
        except (TypeError, ValueError):
            return False

    def __iter__(self):
        for w in count(0,2):
            for r in range(w//4+1):
                for u in words(w,r):
                    yield composition_to_iterated(u)

    def __call__(self, u):
        return composition_to_iterated(iterated_to_composition(u))

    def _repr_(self):
        return "Level-one iterated moments"


class MultipleEisensteinValues_iterated(CombinatorialFreeModule):
    """Shuffle algebra on moment letters (k,j), 0 <= j <= k-2."""
    is_mev_iterated = True

    @staticmethod
    def __classcall_private__(cls, base_ring=QQ):
        return super(MultipleEisensteinValues_iterated,cls).__classcall__(cls,base_ring)

    def __init__(self, base_ring=QQ):
        if base_ring is not QQ:
            raise ValueError("the coefficient field is QQ")
        CombinatorialFreeModule.__init__(self,QQ,_Moments(),
                         category=CommutativeAlgebras(QQ).WithBasis())

    def _repr_(self):
        return "Iterated Eisenstein moments of level 1 over Rational Field"

    def _repr_term(self, u):
        return "I("+",".join("(%s,%s)" % pair for pair in u)+")" if u else "1"

    def _latex_term(self, u):
        return self._repr_term(u)

    def one_basis(self):
        return ()

    def _element_constructor_(self, u, *args):
        if args:
            u = (u,)+args
        if isinstance(u,(tuple,list)):
            if len(u)==2 and not isinstance(u[0],(tuple,list)):
                u = (u,)
            return self.monomial(composition_to_iterated(iterated_to_composition(u)))
        if hasattr(u,"parent") and u.parent() is E:
            return self.from_composition(u)
        return super()._element_constructor_(u)

    def from_composition(self, x):
        return self.sum_of_terms((composition_to_iterated(_pure(m)),c) for m,c in x)

    def composition(self, x):
        return E.sum_of_terms((_label(iterated_to_composition(u)),c) for u,c in x)

    def composition_on_basis(self, u, basering=None):
        if basering is not None and basering is not QQ:
            raise ValueError("the coefficient field is QQ")
        return E.eisenstein(iterated_to_composition(u))

    def D_on_basis(self,k,u):
        return self.composition_on_basis(u).D(k)

    def D(self,k):
        return lambda x: x.composition().D(k)

    def phi_extended(self,u):
        return self.composition_on_basis(u).phi()

    def phi(self,x):
        return self.composition(x).phi()

    def degree_on_basis(self, u):
        return weight(u)

    def product_on_basis(self, u, v):
        return self._from_dict({w:QQ(c) for w,c in shuffle(u,v).items()})

    def half_product_on_basis(self, u, v):
        if not u or not v:
            raise ValueError("half product is undefined on the unit")
        return self._from_dict({u[:1]+w:QQ(c) for w,c in shuffle(u[1:],v).items()})

    def half_product(self, x, y):
        return self.sum(a*b*self.half_product_on_basis(u,v) for u,a in x for v,b in y)

    def dual_on_basis(self, u):
        return (-1)**(weight(u)//2)*self.monomial(tuple((k,k-2-j) for k,j in u[::-1]))

    def dual(self, x):
        return self.sum(c*self.dual_on_basis(u) for u,c in x)

    def reversal(self, x):
        return self.sum_of_terms((u[::-1],c) for u,c in x)

    def coproduct(self, x):
        return deconcatenate(x)

    def coproduct_on_basis(self,u):
        return self.monomial(u).coproduct()

    class Element(CombinatorialFreeModule.Element):
        def composition(self):
            return self.parent().composition(self)

        def dual(self):
            return self.parent().dual(self)

        def reversal(self):
            return self.parent().reversal(self)

        def antipode(self):
            return self.parent().sum_of_terms((u[::-1],(-1)**len(u)*c) for u,c in self)

        def coproduct(self):
            return self.parent().coproduct(self)

        def half_product(self, other):
            return self.parent().half_product(self,other)

        def weight(self):
            return max((weight(u) for u,c in self),default=0)

        def length(self):
            return max((len(u) for u,c in self),default=0)

        degree = weight
        depth = length

        def numerical_approx(self,*args,**kw):
            return self.composition().n(*args,**kw)

        n = numerical_approx

        def simplify(self):
            return self.composition().simplify_dual().iterated()

        def simplify_full(self,*args,**kw):
            return self.composition().simplify_full(*args,**kw)

        def phi(self):
            return self.composition().phi()

        def is_zero(self):
            return self.composition().is_zero()

        def D(self,k):
            return self.parent().D(k)(self)


MEVs_iterated = MultipleEisensteinValues_iterated


def MEV_iterated(*args):
    """Create a real iterated moment from one or more (k,j) pairs."""
    return MEVs_iterated(QQ)(args if len(args)!=1 else args[0])
