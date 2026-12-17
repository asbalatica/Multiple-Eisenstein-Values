# Run in SageMath with the package installed or from its source directory.
from mev import (MultiEisenstein, MultiEisensteins, MultiZeta, from_multizeta,
                 L, xi, M, calM, S, Z, Q, Qind, reduce_Z, hilbert_polynomial)

B = MultiEisensteins(QQ)
x = MultiEisenstein((4,1),(6,1))
assert x.parent() is B
assert x.iterated().composition().is_identical(x)
assert x == MultiEisenstein(4,6,1,1)
print(x, x.n(digits=30, algorithm='check'))
print(x.phi())

V = Z(10,2)
print(V, V.dimension(), V.basis())
print(V.filtration(), V.filtration('length'))
proof = V.reduce(x, trace=True)
print(proof.explain())
assert proof.verify()
assert proof.result == 503/145152000 - 12*xi(3)*xi(5) - 12/5*xi(3,5)
assert from_multizeta(MultiZeta(3,5)) == xi(3,5)
print(x.multizeta_coefficients(basis='brown'))
assert xi(3)*xi(5) in S(10,2)
assert xi(3,5) not in S(10,2)
assert reduce_Z(L(12)^2*xi(3),32,5) == L(12)^2*xi(3)

y = MultiEisenstein(4,10,2,5)
print(y, y.reduce_Z())
assert y.reduce_Z() == L(12)/540 - xi(3)/71280
p = y.reduce_Z(output='sage', basis='brown')
assert p[3,0] == -MultiZeta(3)/71280
assert from_multizeta(p) == y
assert from_multizeta(y.to_multizeta()) == y
assert MultiZeta(3)*L(12) == xi(3)*L(12)
print(p)
print(Q(14,2).reduction(y))
print(Qind(18,3).graded_dimensions())
for constructor in [M,calM,S,Z]:
    U = constructor(18,3)
    print(U,U.dimension(),U.graded_dimensions())
for name in ['S','Z']:
    print(name,hilbert_polynomial(name,18))
V = Z(22,5)
print(V.hilbert_polynomial(), V.length_polynomial())
assert V.length_polynomial(cumulative=True)(1) == V.coradical_polynomial()(1) == 159
assert V.hilbert_polynomial()[4,4] == 18
H = S(22,4).hilbert_quasipolynomial(cumulative=True)
print(H, H.piece(11))
assert H(11) == S(22,4).dimension()
print('All examples passed.')
