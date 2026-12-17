"""Experimental integer relations, kept separate from the rational reductions."""
from dataclasses import dataclass
from math import ceil, log2
from operator import index

from sage.all import QQ, ZZ, RealField, matrix, vector
from .algebra import E, element
from .linear import combine
from .numeric import evaluate


@dataclass(frozen=True)
class NumericalReduction:
    """A rational candidate that passed an independent higher precision test."""
    source: object
    basis: tuple
    coordinates: object
    error: object
    bits: int
    check_bits: int
    is_proven: bool = False

    @property
    def result(self):
        return combine(self.basis,self.coordinates.dict())

    def __repr__(self):
        return f"Numerical candidate for {self.source} = {self.result} (error {self.error.str(truncate=True)})"

    def residual(self,prec=None,algorithm="boisan"):
        return evaluate(self.source-self.result,prec=self.check_bits if prec is None else prec,
                        algorithm=algorithm)


def guess_reduction(x,basis,*,prec=None,height=10**6,check_prec=None,algorithm="fourier"):
    """Find a short integer relation by LLL and retest at higher precision.

    The height bounds the largest entry of the primitive integer relation,
    including its common denominator. Failure provides no independence test.
    This routine works with actual periods, so a quotient needs a list of
    lifts including the lower terms as well.
    """
    x = element(x)
    basis = tuple(map(element,basis))
    height = index(height)
    if height<1:
        raise ValueError("height must be positive")
    n = len(basis)+1
    bits = index(prec) if prec is not None else max(160,(n+1)*(height.bit_length()+4)+64)
    check = index(check_prec) if check_prec is not None else bits+96
    if bits<64 or check<=bits:
        raise ValueError("use at least 64 bits and strictly higher checking precision")
    vals = [evaluate(u,prec=bits+40,algorithm=algorithm) for u in (x,)+basis]
    scale = RealField(bits+40)(2)**bits/max([abs(v) for v in vals]+[1])
    A = matrix(ZZ,n,n+1)
    for i,v in enumerate(vals):
        A[i,i] = 1
        A[i,n] = (v*scale).round()
    B = A.LLL()
    for row in B.rows():
        if not row[0] or max(map(abs,row[:n]))>height:
            continue
        coeff = vector(QQ,[-QQ(c)/row[0] for c in row[1:n]])
        y = combine(basis,coeff.dict())
        method = "boisan" if algorithm!="boisan" else "fourier"
        err = evaluate(x-y,prec=check,algorithm=method)
        scale = max(RealField(check)(1),abs(evaluate(x,prec=check,algorithm=method)))
        if abs(err)<scale*RealField(check)(2)**(-check+12):
            return NumericalReduction(x,basis,coeff,err,bits,check)
    raise ArithmeticError("no relation of the requested height passed the higher precision test")
