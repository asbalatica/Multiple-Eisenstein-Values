"""Regression checks for the Hilbert polynomials and native zeta ring."""
from math import prod
import unittest
from sage.all import QQ, ZZ, PolynomialRing, matrix
from sage.modular.multiple_zeta import Multizeta, Multizetas
from mev import (MultiEisenstein, MultiEisensteins, MultiZeta, MEV, xi, L, Z, S,
                 calM, M, P, D, Q, QZ, Qind, Space, Comparison, ComparisonRequired,
                 hilbert_poly, hilbert_polynomial, hilbert_polynomials, hilbert_series,
                 hilbert_quasipolynomial, hilbert_quasipolynomial_bounds,
                 weight_series, corner_rank, corner_constraints, depth_matrix,
                 from_multizeta, reduce_Z, MultizetaFactors, fword,
                 top_polynomial, hilbert_polynomial_bounds, SAGE_MAX_WEIGHT)
from mev.zetas import phi_dict


class Native(unittest.TestCase):
    def test_normalization(self):
        A = MultiEisensteins(QQ)
        self.assertIs(MultiZeta,Multizeta)
        self.assertTrue(A.has_coerce_map_from(Multizetas(QQ)))
        self.assertEqual(MEV(4,1)+Multizeta(3),0)
        self.assertEqual(Multizeta(3)*L(12),xi(3)*L(12))
        self.assertEqual(MEV(6,1)*Multizeta(3).iterated(),12*xi(5)*xi(3))
        self.assertEqual(A(Multizeta(3,5)),xi(3,5))

    def test_round_trip(self):
        for x in [MEV(),MEV(4,1),MEV(4,6,1,1),MEV(4,10,2,5),xi(3)*L(12)**2,
                  xi(3)*L(12)*L(16)+L(12,2)*xi(3,5),xi(3)-xi(3)]:
            p = x.to_multizeta()
            self.assertIs(p.parent().base_ring(),Multizetas(QQ))
            self.assertEqual(x,from_multizeta(p))
            q = x.reduce_Z(output="sage",basis="brown")
            self.assertEqual(x,from_multizeta(q))
            self.assertTrue(all(set(v)<={2,3} for z in q.dict().values() for v,d in z))
        a = xi(3).to_multizeta()
        self.assertEqual(from_multizeta(a*a),xi(3)**2)
        self.assertEqual(a[3].phi(),Multizeta(3).phi())
        with self.assertRaises(ValueError):
            from_multizeta(a*a.parent().gen())

    def test_explicit(self):
        x = MultiEisenstein(4,10,2,5)
        p = Z(14,2).reduce(x,output="sage")
        self.assertEqual(p.parent().variable_names(),("T","L12_0_1"))
        self.assertEqual(p[3,0],-Multizeta(3)/71280)
        self.assertEqual(p[0,1],QQ(1)/540)
        self.assertEqual(p,x.reduce_Z(output="sage"))
        c = reduce_Z(x,14,2,output="coefficients",basis="brown")
        self.assertEqual(c[((),3)],-Multizeta(3)/71280)

    def test_native_factors(self):
        for x in (xi(3,5)*L(12)**2, xi(3)**6, xi(3,3,3,5,5), xi(3,5,5,7),
                  xi(3,3,3,5,2,2)-xi(3)**6/180):
            a = x.to_multizeta(factored=True)
            self.assertIsInstance(a,MultizetaFactors)
            for c,factors,n,labels in a.terms:
                self.assertTrue(all(z.parent() is Multizetas(QQ) for z in factors))
            self.assertEqual(from_multizeta(a),x)
            if SAGE_MAX_WEIGHT<18:
                self.assertEqual(from_multizeta(x.to_multizeta()),x)
        if SAGE_MAX_WEIGHT<18:
            x = xi(3)**6
            with self.assertRaises(ComparisonRequired):
                x.to_multizeta(factored=False)
            t = x.multizeta_coefficients()[((),18)]
            self.assertIs(t.parent(),Multizetas(QQ))
            self.assertEqual(dict((tuple(v),c) for v,c in t)[(3,)*6],720)


class Hilbert(unittest.TestCase):
    def test_modes(self):
        E = MultiEisensteins(QQ)
        for name in ("calM","S","P","D","Z","Qind","QS","QZ","QD","QP","M"):
            for w in (0,4,10,12,16,18):
                h = hilbert_polynomial(name,w)
                h1 = hilbert_poly(name,w,coradical=False)
                self.assertEqual(h(1,1),h1(1))
                self.assertEqual(h1.parent().ngens(),1)
                self.assertEqual(hilbert_polynomial_bounds(name,w),(h1,h1))
                htop = top_polynomial(name,w)
                for i in range(w//4+1):
                    self.assertEqual(htop[i],h[i,i])
                if name in ("S","Z","P","D","calM"):
                    V = Space(name,w,w//4)
                    self.assertEqual(V.coradical_polynomial()(1),V.dim())
                    self.assertEqual(V.hilbert_poly(cumulative=True)(1,1),V.dim())
                    self.assertEqual(V.length_polynomial(cumulative=True)(1),V.dim())
                    self.assertEqual(V.hilbert_poly(),E.hilbert_poly(w,space=name))
        v = Z(18,4)
        self.assertEqual(v.hilbert_polynomials()[18],v.hilbert_polynomial())
        self.assertEqual(v.hilbert_series()(1,1,1),v.dim())
        hx = v.hilbert_series(half_weight=False,coradical=False)
        self.assertEqual(hx[18,4],4)
        self.assertEqual(hilbert_polynomials("Z",19,include_odd=True)[19],0)
        self.assertEqual(Z(19,4).length_polynomial(cumulative=True)(1),v.dim())
        self.assertEqual(E.coradical_polynomial(18,4,space="Z"),v.coradical_polynomial())
        self.assertEqual(E.hilbert_series(18,space="Z"),v.hilbert_series())

    def test_weight_22(self):
        for r,dim in [(4,153),(5,159)]:
            B = Z(22,r)
            self.assertEqual(B.dim(),dim)
            self.assertEqual(len(B.basis()),dim)
            self.assertEqual(B.length_polynomial(cumulative=True)(1),dim)
            self.assertTrue(B.reduction(B.basis()[-1]).verify())
        self.assertEqual(Z(22,5).filtration("length"),(1,11,58,119,153,159))
        self.assertEqual(Z(22,5).filtration(),(1,22,65,120,153,159))
        self.assertEqual(QZ(22,4).graded_dimensions(),{3:1,4:18})
        self.assertEqual(QZ(22,5).graded_dimensions(),{5:5})
        self.assertEqual([Z(22,5).length_polynomial()[j] for j in range(6)],[0,1,12,24,19,5])
        self.assertEqual(len(QZ(22,4).basis()),19)
        keys,A = corner_constraints(22,4)
        self.assertEqual((A.nrows(),A.ncols(),A.rank()),(2,20,2))
        self.assertEqual(A*depth_matrix(22,4).transpose(),0)
        rows = [phi_dict(x) for x in Z(22,5).basis()]
        T = matrix(QQ,len(rows),len(keys),
                   [m.get((("F",q),),0) for m in rows for q in keys])
        self.assertEqual(T.rank(),18)
        self.assertEqual(T*A.transpose(),0)
        self.assertEqual(corner_rank(22,3),2)

    def test_weight_24(self):
        from mev.higher_zeta import length_four_lift
        from mev.bases import ordered
        from mev.zetas import inverse_word
        for r,dim in ((4,238),(5,259),(6,260)):
            V = Z(24,r)
            self.assertEqual(V.dim(),dim)
            self.assertEqual(len(V.basis()),dim)
            self.assertEqual(V.hilbert_poly(cumulative=True)(1,1),dim)
            self.assertTrue(QZ(24,r).matrix(QZ(24,r).basis()).is_one())
        self.assertEqual(QZ(24,4).graded_dimensions(),{3:3,4:33})
        self.assertEqual(QZ(24,5).graded_dimensions(),{5:15})
        self.assertEqual(QZ(24,6).graded_dimensions(),{6:1})
        self.assertEqual(Z(24,6).length_polynomial().list(),[0,1,14,34,36,15,1])
        a = length_four_lift()
        self.assertTrue(Z(24,4).reduction(a).verify())
        self.assertEqual(from_multizeta(a.reduce_Z(24,4,output="sage")),a)
        for w,d in ((22,4),(24,5)):
            V = Z(24,d,formal=True)
            for q in ordered(w,d):
                self.assertEqual(phi_dict(inverse_word(q)),{(("F",q),):1})
                self.assertIn(fword(q),V)

    def test_series(self):
        for name in ("M","Qind","calM","S","Z","P","D"):
            for r in range(5 if name in ("S","P") else 3):
                for j in [None]+list(range(r+1)):
                    for cumulative in [False,True]:
                        if name in ("Qind","M") and cumulative:
                            continue
                        H = hilbert_quasipolynomial(name,r,j,cumulative=cumulative)
                        for n in range(15):
                            U = Space(name,2*n,r)
                            if name!="M" and not cumulative:
                                U = U.quotient()
                            d = U.dim() if j is None else U.graded_dimensions().get(j,0)
                            self.assertEqual(H(n),d,(name,r,j,n,cumulative))
                            self.assertEqual(H.at_weight(2*n),d)
                            if n>=H.threshold:
                                self.assertEqual(H[n%H.period](n),d)
        self.assertEqual(S(18,4).weight_series(),weight_series("S",4))
        self.assertEqual(P(26,4).hilbert_quasipolynomial(cumulative=True)(13),P(26,4).dim())
        self.assertEqual(Z(18,2).hilbert_quasipolynomial(1)(9),2)
        for n in range(6,17):
            self.assertEqual(hilbert_quasipolynomial("Z",3,2)(n),
                             QZ(2*n,3).graded_dimensions().get(2,0))
        with self.assertRaises(ValueError):
            QZ(18,2).weight_series(cumulative=True)
        for r in range(6):
            lo,hi = hilbert_quasipolynomial_bounds(r)
            for n in range(11):
                self.assertLessEqual(lo(n),calM(2*n,r).dim())
                self.assertLessEqual(calM(2*n,r).dim(),hi(n))

    def test_bounds(self):
        self.assertEqual(M(20,3).bounds(),(81,85))
        self.assertEqual(M(20,4).bounds(),(70,71))
        self.assertEqual(M(20,5).dim(),32)
        a,b = M(20,5).hilbert_polynomial_bounds()
        self.assertEqual((a[3],b[3],a[4],b[4],a[5],b[5]),(81,85,70,71,32,32))
        E = MultiEisensteins(QQ)
        self.assertEqual(E.hilbert_polynomial_bounds(20,space="M"),(a,b))
        self.assertEqual(E.top_polynomial(22,space="M"),M(22,5).top_polynomial())
        for V in [calM(22,4),D(22,4),Q(22,4),M(22,4),Z(26,4)]:
            lo,hi = V.bounds()
            self.assertLessEqual(lo,hi)
        with self.assertRaises(ComparisonRequired):
            Z(26,4).hilbert_poly()

    def test_ungraded_comparison(self):
        a,b,c,d = MEV(),MEV(4,1),MEV(4,2),MEV(4,3)
        C = Comparison.from_periods([a,b,c,d])
        V = Comparison.from_relations(C.labels,C.matrix.right_kernel_matrix())
        self.assertEqual(V.space("calM",4,1).length_polynomial()(1),1)

    def test_raw_symbols(self):
        for w in range(4,19,2):
            for r in range(1,w//4+1):
                V = M(w,r)
                self.assertEqual(len(V.gr(r).basis()),V.graded_dimensions()[r])
        for r,d in [(3,40),(4,35),(5,6)]:
            V = M(22,r)
            B = V.known_subspace()
            self.assertEqual(V.top_dimension(),d)
            self.assertEqual(B.graded_dimensions()[r],d)
            self.assertEqual(len(V.gr(r).basis()),d)
            self.assertTrue(all(x.homogeneous_component(22,r).is_identical(x)
                                for x in B.basis()))
            self.assertTrue(B.reduction(B.basis()[0]+B.basis()[-1]).verify())
            self.assertTrue(V.gr(r).reduction(B.basis()[0]+B.basis()[-1]).verify())


if __name__=="__main__":
    unittest.main()
