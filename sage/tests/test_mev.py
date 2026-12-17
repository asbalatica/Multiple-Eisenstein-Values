"""Run with Sage's Python via python -m unittest discover -s tests."""
import unittest
from itertools import product
from math import factorial
from sage.all import QQ, ZZ, PolynomialRing, identity_matrix, matrix, pari
from sage.modular.multiple_zeta import Multizeta, Multizetas
import multiple_eisenstein as alias
from mev import (MEV, MultiEisenstein, MultiEisensteins, MultiEisenstein_iterated,
                 MultiZeta, Values, xi, L, fword, from_multizeta, from_f_alphabet,
                 reduce_Z, rho_inverse, D_on_compo, coeff_phi, rho_matrix_inverse,
                 minimize_term, dual_composition, S, Z, M, calM, P, D, A, Q,
                 Qind, QD, QS, QP, QZ, hilbert_polynomial, hilbert_series,
                 span, Comparison, ComparisonRequired, NotInSpace, words,
                 triple_constraints, depth_matrix, guess_reduction, dual_endpoint,
                 reduce_double, modular_l_value, top_basis, dual_faces,
                 pair_primitive, composition_to_iterated, iterated_to_composition)
from mev.algebra import E
from mev.reduction import _known
from mev.linear import Echelon
from mev.zetas import phi_dict


class Words(unittest.TestCase):
    def test_construction(self):
        self.assertIs(alias.MultiEisenstein,MultiEisenstein)
        self.assertIs(MultiZeta,Multizeta)
        self.assertIs(E, MultiEisensteins(QQ))
        self.assertIs(E, MultiEisensteins())
        self.assertTrue(MultiEisenstein().is_identical(E.one()))
        x = MultiEisenstein((4,1),(6,2))
        self.assertTrue(x.is_identical(MEV(4,6,1,2)))
        self.assertTrue(x.is_identical(MEV.from_lists([4,6],[1,2])))
        self.assertTrue(x.is_identical(E([(4,1),(6,2)])))
        self.assertEqual((x.weight(),x.length(),x.degree(),x.depth()),(10,2,10,2))
        for u in [(2,1),(5,1),(6,6),(4,0),(4,6,2),((4,1),(6,))]:
            with self.assertRaises(ValueError):
                MEV(u)
        with self.assertRaises(ValueError):
            MEV.from_lists([4],[1,3])
        with self.assertRaises(ValueError):
            L(14)
        with self.assertRaises(ValueError):
            xi(3,1)
        with self.assertRaises(ValueError):
            MultiEisensteins(ZZ)

    def test_shuffle_and_moments(self):
        a,b = MEV(4,1), MEV(6,2)
        self.assertTrue((a*b).is_identical(MEV(4,6,1,2)+MEV(6,4,2,1)))
        self.assertTrue((a**3).is_identical(6*MEV(4,4,4,1,1,1)))
        self.assertEqual(a*b,a.half_product(b)+b.half_product(a))
        u = ((4,1),(6,2))
        m = ((4,0),(6,1))
        self.assertEqual(composition_to_iterated(u),m)
        self.assertEqual(iterated_to_composition(m),u)
        x = MEV(u)
        self.assertTrue(x.iterated().composition().is_identical(x))
        self.assertTrue(MultiEisenstein_iterated(m).composition().is_identical(x))
        self.assertTrue(x.dual().dual().is_identical(x))
        self.assertEqual(x,x.dual())
        self.assertEqual(dual_composition(u),((6,4),(4,3)))
        self.assertEqual(minimize_term((6,5)),(((6,1),),-1))
        self.assertTrue(x.antipode().is_identical(x.reversal()))
        self.assertEqual(len(x.coproduct().support()),3)

    def test_singles(self):
        self.assertEqual(MEV(4,2),-QQ(1)/288)
        self.assertEqual(MEV(4,1),-xi(3))
        self.assertEqual(MEV(6,1),12*xi(5))
        self.assertEqual(MEV(6,5),-12*xi(5))
        self.assertEqual(MEV(6,3),0)
        z = MEV(4,1)-MEV(4,3)
        self.assertFalse(z.is_formally_zero())
        self.assertTrue(z.is_zero())
        self.assertFalse(bool(z))
        self.assertEqual(hash(MEV(4,1)),hash(-xi(3)))
        self.assertEqual(hash(MEV(4,2)),hash(-QQ(1)/288))
        self.assertEqual(xi(2),QQ(1)/24)
        self.assertEqual(xi(4),QQ(1)/1440)

    def test_high_shuffle(self):
        a = MEV(4,1)
        for k in (18,22,30):
            b = MEV(k,1)
            x,y = a*b, a.simplify()*b.simplify()
            self.assertEqual(x,y)
            self.assertEqual(hash(x),hash(y))
            self.assertEqual(span([x,y]).dim(),1)
            self.assertTrue(Z(k+4,2).reduce(x).is_identical(y))
        x = MEV(4,10,2,5)*MEV(12,1)
        self.assertEqual(x.reduce_Z(),-3360*L(12)*xi(11)+QQ(280)/11*xi(3)*xi(11))
        self.assertEqual((a*xi(5)).symbol(),{(3,5):-1,(5,3):-1})
        self.assertEqual((L(12)*a).symbol(),{})


class Explicit(unittest.TestCase):
    def test_sage(self):
        x = MEV(4,6,1,1)
        y = QQ(503)/145152000-12*xi(3)*xi(5)-QQ(12)/5*xi(3,5)
        self.assertTrue(x.reduce_Z().is_identical(y))
        self.assertEqual(x.phi(),QQ(503)/145152000-12*fword(3,5))
        self.assertEqual(rho_inverse(x.phi()),x)
        self.assertEqual(x.D(3),-12*xi(5))
        self.assertEqual(D_on_compo(3,(4,1)),-1)
        self.assertEqual(coeff_phi((4,1),3),-1)
        self.assertEqual(from_multizeta(Multizeta(3,5)),xi(3,5))
        self.assertEqual(from_f_alphabet(Multizeta(3,5).phi()),xi(3,5))
        self.assertEqual(x.phi_as_vector(),Z(10,2,formal=True).coordinates(y))
        self.assertEqual(xi(2).single_valued(),0)
        self.assertEqual(xi(3).single_valued(),2*xi(3))
        labels = x.multizeta_coefficients(basis="brown")
        self.assertTrue(all(v.parent() is Multizetas(QQ) for v in labels.values()))
        self.assertTrue(all(set(u)<={2,3} for v in labels.values() for u,c in v))
        B = E.basis_brown(10,2)
        self.assertEqual(rho_matrix_inverse(10,2,basis=B),identity_matrix(QQ,8))
        self.assertEqual(len(E.basis_filtration(10,2)),8)

    def test_mixed(self):
        x = MEV(4,10,2,5)
        y = L(12)/540-xi(3)/71280
        self.assertTrue(Z(14,2).reduce(x).is_identical(y))
        self.assertTrue(x.simplify_full(Z(14,2)).is_identical(y))
        self.assertEqual(x.multizeta_coefficients()[(((12,0,1),),0)],QQ(1)/540)
        t = MEV(8,4,4,7,2,2)
        val = 11*L(12,1)/2592000+239*xi(3)/241920000-413*xi(11)/120
        self.assertTrue(Z(16,3).reduce(t).is_identical(val))
        self.assertEqual(MEV(4,8,1,1),360*fword(3,7)-QQ(83)/24837120)
        self.assertEqual(reduce_Z(L(12)**2*xi(3),32,5),L(12)**2*xi(3))
        self.assertEqual(S(28,4).reduce(L(12)**2),L(12)**2)
        self.assertIn(xi(3)**2*xi(7),S(16,3))
        self.assertNotIn(xi(3,5),S(10,2))
        self.assertNotIn(L(12),S(13,2))
        self.assertNotIn(L(12),S(14,1))
        self.assertIn(xi(3,5),Z(10,2))
        self.assertNotIn(MEV(4,10,1,1),Z(14,2))
        with self.assertRaises(NotInSpace):
            S(10,2).reduce(xi(3,5))

    def test_associator_pair(self):
        y = MEV(6,16,1,1)+MEV(4,18,1,1)/6
        z = Z(22,2).reduction(y)
        self.assertTrue(z.verify())
        self.assertTrue(all(t in ("L","Z") for m,c in z.result for t,u in m))
        self.assertLess(abs(z.residual(55)),1e-50)
        self.assertTrue(y.reduce_Z().is_identical(z.result))
        self.assertEqual(reduce_double((18,10,3,4)),MEV(18,10,3,4))

    def test_missing_triple(self):
        keys,A = triple_constraints(18)
        self.assertEqual(A.rank(),1)
        j = A.pivots()[0]
        self.assertNotIn(fword(keys[j]),Z(18,3))
        self.assertIn(fword(keys[j]),Z(20,3))
        self.assertTrue(depth_matrix(18,4).is_immutable())


class Spaces(unittest.TestCase):
    def test_table(self):
        expected = [(10,7,8,7,8),(12,10,12,11,13),(14,14,18,16,22),
                    (16,19,25,23,35),(18,25,34,33,54),(20,33,45,47,82),
                    (22,42,58,65,119),(24,53,73,90,168)]
        for w,*values in expected:
            self.assertEqual([f(w,r).dimension() for r in (2,3) for f in (S,Z)],values)
        self.assertEqual([M(18,j).dim() for j in range(5)],[0,2,21,50,34])
        self.assertEqual([calM(18,j).dim() for j in range(5)],[1,9,38,64,69])
        self.assertEqual(Q(18,3).graded_dimensions(),{2:6,3:10})
        self.assertEqual(Qind(18,3).graded_dimensions(),{2:4,3:3})
        self.assertEqual([f(20,5).dim() for f in (calM,P,D,Z)],[124,109,110,98])
        self.assertEqual(Qind(0,0).dim(),0)
        self.assertEqual(M(0,0).dim(),1)
        self.assertEqual(calM(1,0).basis(),(E.one(),))
        self.assertEqual(calM(13,7).dim(),calM(12,3).dim())
        self.assertEqual(calM(44,2).dim(),560)
        self.assertEqual(M(44,2).dim(),103)
        for f in (Q,Qind,QS,QZ,QD,QP,M):
            self.assertEqual(f(13,2).basis(),())
            self.assertEqual(f(13,2).dimension(),0)

    def test_hilbert(self):
        R = PolynomialRing(ZZ,names=("y","t"))
        y,t = R.gens()
        hs = y*t+y**2*(2*t+3*t**2)+y**3*(t**2+3*t**3)+y**4*t**4
        hz = y*t+y**2*(2*t+6*t**2)+y**3*(t**2+9*t**3)+4*y**4*t**4
        self.assertEqual(S(18,4).hilbert_polynomial(),hs)
        self.assertEqual(hilbert_polynomial("Z",18),hz)
        self.assertEqual(hilbert_polynomial("Z",18,coradical=False),hz(t=1))
        for name,make in (("calM",calM),("P",P),("D",D),("Z",Z),("S",S)):
            self.assertEqual(hilbert_series(name,18)(1,1,1),make(18,4).dim())
            self.assertEqual(hilbert_polynomial(name,19),0)
            self.assertEqual(hilbert_polynomial(name,0),1)

    def test_filtration(self):
        for v in [M(14,2),calM(14,3),S(14,3),Z(14,3),Q(14,2),Qind(14,2),P(14,2),D(14,2)]:
            self.assertEqual(len(v.basis()),v.dim(),v)
            self.assertEqual(v.filtration()[-1],v.dim(),v)
            for j in range(v.r+1):
                for U in (v.gr(j),v.C(j)):
                    self.assertEqual(U.dim(),len(U.basis()),U)
                    if U.dim():
                        self.assertTrue(U.reduction(U.basis()[0]).verify())
        self.assertEqual(S(10,2).filtration("length"),(1,5,7))
        self.assertEqual(Z(10,2).filtration("weight")[-1],8)
        self.assertEqual(Q(22,4).gr(3).dim(),11)
        self.assertEqual(Qind(26,5).gr(4).dim(),5)
        self.assertEqual(len(Q(22,4).edge_basis()),31)
        self.assertEqual(Q(26,6).gr(4).dim(),0)
        self.assertEqual(Z(28,6).C(1).dim(),45)
        a = MEV((4,1),(6,1),(4,1),(4,1),(6,1))
        self.assertTrue(calM(24,5).gr(5).reduce(a).is_identical(a))
        self.assertTrue(Qind(24,5).gr(5).reduction(a).verify())

    def test_reduction(self):
        x = MEV(4,10,2,5)
        v = Q(14,2)
        r = v.reduce(x,trace=True)
        self.assertTrue(r.verify())
        self.assertFalse(r.lower.is_formally_zero())
        self.assertEqual(x,r.result+r.lower)
        self.assertEqual(r.result,E.sum(a*y for a,y in r.terms()))
        self.assertTrue(r.steps and r.explain())
        self.assertEqual(v.coordinates(x),r.coordinates)
        self.assertEqual(v.reduce_to_words(x),v.reduce_to_words(x,trace=True).result)
        self.assertEqual(len(Qind(18,3).word_basis()),7)
        xs = [MEV(4,1),MEV(4,3),xi(3),1]
        U = span(xs)
        self.assertEqual(U.dim(),2)
        self.assertEqual(U.relations(xs)*U.matrix(xs),0)
        self.assertEqual(U.relations(xs).nrows(),2)
        self.assertTrue(U.reduce(xs[2],trace=True).verify())
        with self.assertRaises(NotInSpace):
            U.reduce(xi(5))

    def test_generated(self):
        B = A(14,2)
        self.assertEqual(B.transcendence_degree(),len(B.gens()))
        self.assertEqual(B.C(2).dim(),len(B.C(2).basis()))
        self.assertEqual(B.gr(2).dim(),B.hilbert_polynomial(2)[2])
        self.assertTrue(B.C(2).reduction(xi(3)*xi(5)).verify())
        self.assertEqual(A(0,0).basis(),(E.one(),))

    def test_comparison(self):
        a,b,c,d = E.one(),MEV(4,1),MEV(4,2),MEV(4,3)
        labels = [a,b,c,d]
        C = Comparison.from_periods(labels)
        ZC = Comparison.with_expansions(labels,C.matrix,C.degrees,[xi(3)],
                                         matrix(QQ,4,1,[0,-1,0,0]))
        self.assertEqual(ZC.space("Z",4,1).dim(),2)
        self.assertEqual(ZC.space("Z",4,1).reduce(b),-xi(3))
        F = Comparison.from_tests(labels,[C.matrix,C.matrix[1:]])
        self.assertEqual(F.space("calM",4,1).filtration(),(1,2))
        T = Comparison.from_relations(labels,C.matrix.right_kernel_matrix())
        self.assertEqual(T.space("M",4,1).dim(),2)
        with self.assertRaises(ComparisonRequired):
            T.space("M",4,1).graded_dimensions()
        with self.assertRaises(TypeError):
            Comparison([a],[[1.0]])
        with self.assertRaises(ValueError):
            Comparison([a,a],[[1,2]])
        H = Comparison.from_operators([a,b],[[1,0],[0,-1]],[[1,0],[-124,125]])
        self.assertEqual(H.span([a,b]).dim(),2)


class Evaluation(unittest.TestCase):
    def test_arithmetic_after_batch_transport(self):
        from mev import multiple_eisenstein_value, multiple_eisenstein_values
        from mpmath import mp
        requests = [([4], [1]), ([6], [2]), ([4], [1])]
        for holomorphic in (False, True):
            a,b,c = multiple_eisenstein_values(requests, dps=32, workers=1,
                                               holomorphic=holomorphic, full_output=True)
            ref = multiple_eisenstein_value([4], [1], dps=32, holomorphic=holomorphic)
            self.assertLess(abs(a.value-ref),mp.mpf('1.e-32'))
            self.assertEqual(a.value, c.value)
            self.assertAlmostEqual(complex(a.value+b.value),complex(ref)+complex(b.value))
            self.assertLess(float(a.truncation_bound+a.precision_delta),1.e-31)

    def test_values(self):
        for x in (MEV(4,1),MEV(4,6,1,2),MEV(4,4,6,1,2,4),MEV(4,4,4,4,1,2,3,1)):
            a = x.n(prec=137,algorithm="check")
            self.assertEqual(a.parent().precision(),137)
            for method in ("boisan","fourier","brown"):
                self.assertLess(abs(x.n(prec=165,algorithm=method)-a),2**-132)
        self.assertLess(abs(MEV(4,1).n(prec=175)+xi(3).n(prec=175)),1e-50)
        self.assertEqual(Values((4,1),prec=91),MEV(4,1).n(prec=91))
        self.assertEqual(len(Values.batch([(4,1),(4,2)])),2)
        self.assertEqual(len(S(6,1).numerical_values()),3)
        self.assertEqual(Values.pari_eval((4,1)).type(),"t_REAL")
        self.assertEqual(L(12).n(prec=125),modular_l_value(12,prec=125))
        with self.assertRaises(ValueError):
            xi(3).n(prec=55,digits=20)
        with self.assertRaises(ValueError):
            xi(3).n(algorithm="unknown")

    def test_recognition(self):
        x = MEV(4,10,2,5)
        a = guess_reduction(x,[L(12),xi(3)])
        self.assertFalse(a.is_proven)
        self.assertEqual(a.result,x)
        self.assertLess(abs(a.residual()),1e-50)

    def test_dual(self):
        for k in [(4,4),(4,6,8),(10,4,12)]:
            self.assertTrue(all(a.is_zero() for a in dual_endpoint(k,periods=_known)))


if __name__=="__main__":
    unittest.main()
