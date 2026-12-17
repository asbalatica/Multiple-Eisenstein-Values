"""Geometrically convergent MZVs using shared fixed-point polylogarithm series."""

from math import ceil, log2, factorial
from operator import index
from mpmath import mp


def word(indices):
    return tuple(b for a in indices for b in (1,)+(0,)*(a-1))


def exponents(bits):
    out = []
    for b in bits:
        if b:
            out.append(1)
        else:
            out[-1] += 1
    return tuple(out)


def multiple_zeta_batch(indices_list, dps=600):
    """Evaluate convergent ordinary MZVs to ``dps`` absolute decimal places.

    Shared fixed-point harmonic sums evaluate the path split at 1/2. All
    rounding is downwards until conversion to mpf. Extra guard bits and a
    geometric tail bound cover the requested precision, also for large depth.
    The returned mpf objects retain their own multiprecision mantissas.
    """
    dps = index(dps)
    if dps < 1:
        raise ValueError("dps must be positive")
    indices_list = [tuple(map(index, a)) for a in indices_list]
    if not indices_list:
        return {}
    if any(not a or min(a) < 1 or a[-1] < 2 for a in indices_list):
        raise ValueError("Positive indices with last index >=2 required")
    weight = max(map(sum, indices_list))
    bits = ceil((dps+100)*log2(10))+12*weight
    # U bounds every half-path polylogarithm and its harmonic error sum.
    # Sum n^r/2^n <= 2^(r+1) r!, and all word depths are <= weight.
    upper = (1 << (weight+2))*factorial(weight)
    target_bits = ceil((dps+40)*log2(10))
    while True:
        cutoff = max(bits+30*weight, 4*weight)
        # For n >= 4*weight the ratio of successive tail terms is < 2/3.
        while (6*(weight+1)*upper*(cutoff+1)**weight).bit_length()-cutoff > -target_bits:
            cutoff += max(32, weight)
        rounding = (weight+1)*(2*upper+1)*(cutoff+weight*upper)
        required = target_bits+rounding.bit_length()+2
        if bits >= required:
            break
        bits = required
    scale = 1 << bits
    splits = {}
    targets = set()
    for indices in indices_list:
        w = word(indices)
        splits[indices] = [(exponents(w[:j]), exponents(tuple(1-b for b in w[j:][::-1])))
                           for j in range(len(w)+1)]
        for a, b in splits[indices]:
            targets.update((a, b))
    targets.discard(())
    states = {()}
    for target in targets:
        states.update(target[:j] for j in range(1, len(target)))
    states = sorted(states, key=lambda a: (len(a), a))
    positions = {a: i for i, a in enumerate(states)}
    updates = [(positions[a], positions[a[:-1]], a[-1]) for a in states if a][::-1]
    targets = sorted(targets)
    queries = [(positions[a[:-1]], a[-1]) for a in targets]
    h = [scale]+[0]*(len(states)-1)
    sums = [0]*len(targets)
    max_power = max([a[-1] for a in states if a]+[a[-1] for a in targets])
    for n in range(1, cutoff+1):
        powers = [1, n]
        for _ in range(2, max_power+1):
            powers.append(powers[-1]*n)
        for i, (parent, power) in enumerate(queries):
            sums[i] += (h[parent]//powers[power]) >> n
        for i, parent, power in updates:
            h[i] += h[parent]//powers[power]
    polylogs = dict(zip(targets, sums))
    polylogs[()] = scale
    c = mp.clone()
    c.dps = dps+30
    return {
        indices: c.mpf(sum(polylogs[a]*polylogs[b] for a, b in pairs))/c.mpf(scale)**2
        for indices, pairs in splits.items()
    }


def hoffman_indices(weight):
    if weight == 0:
        return [()]
    return [(a,)+tail for a in (2, 3) if a <= weight
            for tail in hoffman_indices(weight-a)]
