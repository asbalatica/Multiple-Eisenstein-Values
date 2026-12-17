"""Certified subspaces and dimension bounds outside the solved rectangles."""
from collections import Counter
from functools import cache
from math import comb

from ._kernels.common import dims, compositions
from .algebra import E, MEV, xi, words, weight, ComparisonRequired, NotInSpace
from .bases import ordered, product_list, top_basis, _multisets
from .linear import Echelon, LinearSpan, combine, top_symbol, word_symbol
from .reduction import ambient_degree, presentation
from .zetas import phi_dict

# The two recursions of Section 14.  Adapted from verify/walks.py.
def h(p):return max(4,p+2+p%2)
def k(j):return max(6,h(j))
def near(d,j):return d+2*j+2-h(j)
def far(d,j):return d+2*j+2-k(j)

@cache
def targets(d,b):
    # The factor at b maps the new starting plane into an
    # Eisenstein letter followed by the old plane.
    possible=range(abs(d-b)+2,d+b-1,2)
    return tuple(e for e in possible if dims(e) and (
        e!=d or b%4==0 or dims(d)>=2))

def walks(W,R):
    z=Counter()
    for d in range(12,W,2):
        if not dims(d):continue
        for j in range((W-d)//2):
            v=d+2*j+2
            z[v,2]+=2*dims(d)
            states=Counter({(v,d):1})
            for r in range(3,R+1):
                nxt=Counter()
                for (w,x),c in states.items():
                    for b in range(4,min(near(d,j),W-w+1),2):
                        for e in targets(x,b):
                            nxt[w+b,e]+=c
                for (w,e),c in nxt.items():
                    z[w,r]+=2*c*dims(e)
                states=nxt
                if not states:break
    return z

def inner(W,R):
    z=Counter()
    for d in range(12,W,2):
        if not dims(d):continue
        for j in range((W-d)//2):
            for p in range(j,W):
                a=h(p)
                if a>=far(d,j):break
                v=d+2*j+2+a
                if v>W:break
                assert v<=d+2*p+2+h(j)
                for r in range(3,R+1):
                    w=v+4*(r-3)
                    if w>W:break
                    if r==3 and j==0 and a==p+2:continue
                    z[w,r]+=1
    return z



@cache
def walk_profile(w,r):
    """Lower polynomial in weight, length and coradical degree."""
    tab = Counter({(0,0,0):1})
    for j in range(1,min(r,w//4)+1):
        for v in range(4*j,w+1,2):
            tab[v,j,j]=comb(v//2-j-1,j-1)
    for (v,j),m in (walks(w,r)+inner(w,r)).items():
        if j>r:
            continue
        for (u,l,b),a in list(tab.items()):
            for i in range(1,1+min((r-l)//j,(w-u)//v)):
                tab[u+i*v,l+i*j,b+i*(j-1)] += a*comb(m+i-1,i)
    return dict(tab)


def walk_bound(w,r,c=None):
    if c is None:
        c = r
    return sum(m for (v,j,h),m in walk_profile(w,r).items() if h<=c)


class KnownSpan(LinearSpan):
    """Only the certified part is used. Non-membership is inconclusive."""
    def reduction(self,x):
        try:
            return super().reduction(x)
        except NotInSpace as exc:
            raise ComparisonRequired("outside the constructed subspace. "
                                     "A joint comparison is required to decide membership.") from exc


@cache
def raw_top(w,r):
    """Actual exact-weight words giving a basis on gr^C_r M(w,r).

    Their symbols can contain odd words of smaller assigned weight,
    through the internal deletion terms. Keep every such coordinate.
    """
    if min(w,r)<0 or w%2 or w<4*r or (r==0 and w):
        return ()
    selected=list(top_basis(w,r,True))
    target=comb(w//2-r,r)
    if len(selected)==target or r<=1:
        return tuple(selected)
    A=Echelon()
    for i,x in enumerate(selected):
        A.insert(top_symbol(x),i)
    for u in words(w,r):
        if A.insert(word_symbol(u),len(A))[0]:
            selected.append(MEV(u))
            if len(selected)==target:
                break
    return tuple(selected)


def _raw_products(w,r):
    """Product-space representatives padded to exactly w and r.

    Use the actual double words chosen in the associated quotient.
    Replacing corrected doubles by these words is triangular over
    all-one words, so the corresponding product basis stays independent.
    """
    from .reduction import double_data
    pool=[]
    for u in double_data(w)[0]:
        if len(u)==2 and weight(u)<=w and any(s!=1 for k,s in u):
            pool.append((weight(u),2,MEV(u)))
    pool.sort(key=lambda v:v[:2])
    for x,v,l,_ in _multisets(pool,w,r):
        for j in range(r-l+1):
            missing=r-j-l
            budget=w-v-4*missing
            if budget<4*j:
                continue
            for y in top_basis(budget,j,quotient=not missing):
                # Each extra factor has a nonzero rational even moment.
                # Multiplication shuffles them into exact-length words.
                if missing:
                    y *= MEV(4,2)**(missing-1)*MEV(budget-y.weight()+4,2)
                yield x*y


@cache
def known_raw(w,r):
    """A certified subspace of a raw span, including all of its top grade."""
    from .products import product_model,degree
    products=tuple(_raw_products(w,r))
    symbols=Echelon()
    for i,x in enumerate(products):
        symbols.insert(top_symbol(x),i)
    extra=[]
    for x in raw_top(w,r):
        if symbols.insert(top_symbol(x),len(products)+len(extra))[0]:
            extra.append(x)

    def model(x):
        sym=top_symbol(x) if x.length()==r else {}
        rem,coef=symbols.clear(sym)
        if rem or x.length()>r:
            raise ComparisonRequired("this symbol is outside the constructed exact span")
        high={i-len(products):b for i,b in coef.items() if i>=len(products)}
        row=product_model(x-combine(extra,high)) if high else product_model(x)
        for i,b in high.items():
            row[(("H",(i,)),)]=b
        return row

    def grade(m):
        return r if m and m[0][0]=="H" else degree(m)

    B=KnownSpan(products+tuple(extra),model,grade,
                method="exact-weight shuffle products and full coradical symbols")
    if B.dim()!=len(products)+len(extra) or B.graded_dimensions().get(r,0)!=len(raw_top(w,r)):
        raise ArithmeticError("inconsistent exact-weight product or symbol ranks")
    return B


@cache
def raw20(r):
    """Intersect the exact span in the presentation with a known independent lift.

    A relation between residual rows gives a linear combination of *exact*
    words in the independent subspace. The number of independent residual
    rows is the maximum remaining error in the dimension.
    """
    from .spaces import calM
    if r not in (3,4,5):
        raise ValueError("expected length 3, 4 or 5")
    V = calM(20,r)._linear()
    B = KnownSpan((),presentation,ambient_degree,method="exact-weight intersection at 20")
    full, residual = Echelon(ambient_degree), Echelon(ambient_degree)
    lifts = []
    for u in words(20,r):
        x = MEV(u)
        row = presentation(x)
        if not full.insert(row,len(full))[0]:
            continue
        rem = V.reducer.clear(row)[0]
        ok,c = residual.insert(rem,len(lifts))
        if ok:
            lifts.append(x)
        else:
            if not B.append(x-combine(lifts,c)):
                raise ArithmeticError("incorrect intersection rank")
    return B,len(full)


@cache
def known_z(w,r,formal=False):
    """Lower span using singles, doubles, constrained triples, products and Saad."""
    from .spaces import Z, QZ, S, _explicit_model
    w,r = w//2*2,min(r,w//4)
    if r<=3 or w<=20:
        return Z(w,r,formal=formal)._linear()
    B = KnownSpan((),_explicit_model,ambient_degree,
                  method="certified subspace of Z by products and convergent multizetas")
    for x in S(w,r).basis():
        B.append(x)
    for x in Z(w,3,formal=formal).basis():
        B.append(x)
    # Each decomposition costs the sum of both weight and length. Use
    # representatives of successive quotients for the first factor.
    for i in range(1,r//2+1):
        for v in range(4*i,w-4*(i if i>1 else 1)+1,2):
            if i<=3 or v<=20:
                first = QZ(v,i,formal=formal).basis()
            else:
                first = known_z(v,i,formal).basis()
            if not first:
                continue
            second = known_z(w-v,r-i,formal).basis()
            for x in first:
                for y in second:
                    B.append(x*y)
    for j in range(4,r+1):
        for v in range(4*j,w+1,2):
            # The shipped comparison covers all these convergent lifts.
            # Other top symbols are available separately via depth_matrix.
            if v-j>18:
                continue
            for q in ordered(v,j):
                try:
                    B.append(xi(q))
                except ComparisonRequired:
                    continue
    if w>=24 and r>=4:
        from .higher_zeta import G19, G20, length_four_lift
        # The extra weight-18 direction descends to length four by the
        # 77-column associator calculation in tools/verify_z24.py.
        B.append(length_four_lift())
        for q in G20:
            B.append(xi(q))
        if r>=5:
            for q in G19:
                B.append(xi(q))
    return B
