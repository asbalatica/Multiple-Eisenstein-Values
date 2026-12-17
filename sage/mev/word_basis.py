"""Individual representatives from Section 18 of the level-one manuscript.

The candidate order, Lyndon filter and first four edge lists are adapted
from the companion verify/word_basis.py.  Linear algebra is shared with
the package so that the same pivots can also be used for reduction.
"""
from .algebra import MEV, ComparisonRequired
from .linear import LinearSpan

def factors(word):
    """Nonincreasing Lyndon factorisation, using the usual pair order."""
    i, n = 0, len(word)
    while i < n:
        j, k = i + 1, i
        while j < n and word[k] <= word[j]:
            k = i if word[k] < word[j] else k + 1
            j += 1
        step = j - k
        while i <= k:
            yield word[i:i+step]
            i += step


def _weights(w, r):
    if r == 0:
        if w == 0:
            yield ()
    elif r == 1:
        if w >= 4 and w % 2 == 0:
            yield (w,)
    elif w >= 4*r and w % 2 == 0:
        for k in range(4, w-4*(r-1)+1, 2):
            for rest in _weights(w-k, r-1):
                yield (k,) + rest


def _words(w, r):
    """Lexicographic order on pairs, including when the weight tuple varies."""
    if r == 0:
        if w == 0:
            yield ()
        return
    if w < 4*r or w % 2:
        return
    for k in range(w if r == 1 else 4, w-4*(r-1)+1, 2):
        for s in range(1, k):
            for tail in _words(w-k, r-1):
                yield ((k, s),) + tail


def _allowed(word, exact):
    for part in factors(word):
        if len(part) == 1:
            if part[0][1] > (2 if exact else 1):
                return False
        elif sum(2*s-k for k, s in part) > 0:
            return False
    return True


def delta_words(r, length=None):
    """The lists D_{r,l} in Theorem 18.7, with l increasing."""
    for l in range(2, r+1) if length is None else (length,):
        if not 2 <= l <= r:
            raise ValueError("expected 2 <= length <= r")
        prefix = ((4, 1),)*(r-l) + ((6, 1),)
        if l == 2:
            for c in (2, 3):
                yield prefix + ((8, c),)
            continue
        pairs = [(1, 2), (1, 3), (2, 2), (1, 4)]
        if l >= 4:
            pairs.append((1, 1))
        for a, c in pairs:
            yield prefix + ((8, c),) + ((4, 2),)*(l-3) + ((4, a),)


def _delta_ind(r):
    """The additional Lyndon words of Corollary 18.8."""
    if r >= 2:
        for word in delta_words(r, r):
            yield word[:1:-1] + word[:2]


def edge_words(r, t, ind=False):
    """A basis of Q_{4r+2t,r} modulo C_{r-2}, optionally modulo products."""
    if r < 1 or not 0 <= t <= 3:
        raise ValueError("expected r >= 1 and 0 <= t <= 3")
    for ks in _weights(4*r+2*t, r):
        word = tuple((k, 1) for k in ks)
        if not ind or len(tuple(factors(word))) == 1:
            yield word
    if t == 3:
        yield from (_delta_ind(r) if ind else delta_words(r))


def _candidates(w, r, space):
    if space == 'ind' and not r:
        return
    for ks in _weights(w, r):
        word = tuple((k, 1) for k in ks)
        if space != 'ind' or len(tuple(factors(word))) == 1:
            yield word
    extra = _delta_ind if space == 'ind' else delta_words
    fixed = tuple(extra(r)) if w == 4*r+6 else ()
    yield from fixed
    for word in _words(w, r):
        if all(s == 1 for _, s in word) or word in fixed:
            continue
        if _allowed(word, space == 'exact'):
            if space != 'ind' or len(tuple(factors(word))) == 1:
                yield word



def edge_basis(w,r,*,indecomposable=False):
    """Representatives for Q(w,r) modulo C_(r-2), w=4r,4r+2,4r+4,4r+6."""
    if w%2 or not 0<=w-4*r<=6:
        raise ValueError("expected w=4r+2t with t=0,1,2,3")
    return tuple(MEV(u) for u in edge_words(r,(w-4*r)//2,indecomposable))


def candidates(v):
    if v.name not in ("M","calM"):
        raise ValueError("the individual word basis is defined for M, calM, Q and Qind")
    if v._empty():
        return
    w,r = v._cutoffs()
    if v.is_quotient or v.name=="M":
        mode = "exact" if v.name=="M" else "ind" if v.ind else "graded"
        yield from map(MEV,_candidates(w,r,mode))
    else:
        for j in range(r+1):
            for a in (range(4*j,w+1,2) if j else (0,)):
                yield from map(MEV,_candidates(a,j,"filtered"))


def select(v):
    """Echelon selection with the very same denominator as v."""
    rank = v.dimension()
    old = v._linear()
    B = LinearSpan((),old.model,old.degree,old.denominator(),
                   method="individual Eisenstein basis via "+old.method)
    if not rank:
        return B
    for x in candidates(v):
        # A partial presentation may contain redundant coordinates.
        # Count a word only after expressing its image in the certified
        # span, including the denominator of a quotient.
        try:
            if old.reducer.clear(old.model(x))[0]:
                continue
        except ComparisonRequired:
            continue
        if B.append(x) and B.dimension()==rank:
            return B
    raise ComparisonRequired("the available comparison did not span the requested word basis")
