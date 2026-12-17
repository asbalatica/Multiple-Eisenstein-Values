The explicit subspace at weights 22 and 24
===========================================

.. currentmodule:: mev

In length three the missing triple of Section 19 of the manuscript
gives the first restriction on the ordered odd words. At weight 22
there is room to put a letter of exponent three on either side of the
first such triple. The resulting two restrictions in length four
are independent of the two restrictions in length three. This page
describes the additional calculation and its :ref:`hypotheses
<rank-assumptions>`.

.. sage::

   from mev import S, Z, QZ
   S(22, 5).filtration("length")
   Z(22, 5).filtration("length")
   QZ(22, 4).graded_dimensions()
   Z(22, 5).hilbert_polynomial()

Ordered tests
-------------

.. function:: corner_constraints(w, r)

   Return a tuple of ordered odd words :math:`(q_1,\ldots,q_r)`,
   :math:`\sum(q_i+1)=w`, and a rational matrix with those columns.
   A row tests the coefficients of the indicated pure Tate words.
   These are necessary conditions on the highest weight component of
   the explicit subspace. In general they need not give all conditions.

.. function:: corner_rank(w, r)

   Rank of the preceding equations, using sparse elimination. In
   length three this gives :math:`a_{w-4}`. For the full system of
   length-three equations through weight :math:`w` use
   :func:`triple_constraints`.

   .. sage::

      from mev import corner_constraints, corner_rank, depth_matrix
      words, A = corner_constraints(22, 4)
      A.dimensions(), A.rank(), corner_rank(22, 3)
      D = depth_matrix(22, 4)
      D.rank(), (A * D.transpose()).is_zero()

Here is the test in the conventions of Sections 14, 18 and 19.
Write :math:`u_k=e_kY^{k-2}` and fix a cusp plane of weight :math:`d`.
Let :math:`a\ge4` be even and put :math:`p=a-2`. Use the ordered
plane pair in the proof of the missing triple, with twists :math:`p,0`
and nonzero alternating pairing. Its Tate exponent and least weight are

.. math::

   Q_0=d+p+1,\qquad v=Q_0+3=a+d+2.

At this weight the inner element is a nonzero scalar multiple of

.. math::

   B=[u_a,\mathcal P_{f,0}(Y^{d-2})].

Choose any ordered list of :math:`r-3` odd Tate exponents :math:`q_i\ge3`
such that :math:`v+\sum_i(q_i+1)=w`. Insert the consecutive plane
pair at any position in this list. The resulting ordered test on
Eisenstein coefficients agrees, up to a common nonzero factor, with
the Tate test obtained by inserting the three-letter expansion of
:math:`B` at that position. In the expansion replace each :math:`u_k`
by the letter of exponent :math:`k-1` divided by
:math:`\gamma(k)=-(k-2)!/2`.

Why the test has this form
--------------------------

Use the factor decomposition in the proof of the explicit cost lemma.
An original letter or an inserted inner term starts each factor.
All subsequent substitutions on that factor are equivariant and
increase its length. A factor using only Tate inputs of total exponent
:math:`Q` in :math:`s` Eisenstein slots has weight at least
:math:`Q+s`. On an original Eisenstein letter of weight :math:`k`
the exact weight is :math:`k+2Q`. A single Tate insertion of exponent
:math:`q` starts with :math:`u_{q+1}`. Substitution on that letter
increases weight by twice the exponent of the substitution. Thus
equality in the minimum cost for Tate inputs requires separate
one-letter insertions.

For the plane pair there are three possibilities.

* Two separate original parabolic letters cost at least
  :math:`v(d,0)+v(d,p)=2Q_0+2>Q_0+3`, where
  :math:`v(d,j)=d+2j+2`. Further Tate substitutions add twice
  their exponents. A single original parabolic letter cannot absorb
  both inputs because the tensor square of the plane has no copy of
  the plane. On an original Eisenstein letter the alternating pairing
  raises the weight by :math:`2Q_0`.
* If a Tate inner term starts the factor containing the pair, a
  one-letter start has the same excessive weight increase. A start
  in at least three letters gives too many slots for the weight
  by the exponent bound. For a two-letter start, an Eisenstein pair
  has the excessive increase :math:`2Q_0` again. The other possible
  invariant uses two copies of :math:`C_f`. Its initial Tate exponent
  is at most :math:`d-1`, since
  :math:`C_f=V_{d-2}\otimes H_f^\vee` and the alternating line in
  :math:`(H_f^\vee)^{\otimes2}` has exponent :math:`d-1`. Both
  parabolic letters have to be replaced. Their cost :math:`2Q_0+2`
  exceeds even :math:`d+Q_0+3`.
* If the first plane input starts the factor, its inner term has
  length at least two. For equality the initial term must have
  length two and type :math:`[E_k,C_f]`. The formula for the plane
  variation in Section 18 gives :math:`k\ge b_p=a`. Replacing the
  parabolic letter costs :math:`d+2`. Any further Tate substitution
  adds twice its exponent, so equality forces :math:`k=a` and no
  such substitution. This is the displayed bracket :math:`B`.

Consequently only the minimal insertions survive. The endpoint
operator :math:`b\mapsto(x\mapsto(b|S)x-xb)` preserves Lie brackets.
Expanding the bracket as an ordered tensor therefore gives exactly
the indicated linear combination of Tate tests, also in the presence
of the other insertions. All terms with additional output slots
exceed the weight cutoff.

On the explicit candidate space the two plane directions kill the
mixed Tate functions. Detecting them on two modular factors would
already exceed the same weight budget. The Tate row must therefore
vanish. Independence between different lengths follows by restricting
to the pure Tate words of the indicated weights and lengths. On those
words the tests read the corresponding ordered coefficients.

Matching lower rank
-------------------

In the weight-22 rectangle the unrestricted count from the explicit
cost lemma is 157 in length at most four and 163 in length at most
five. The two triple rows and the two length-four rows reduce these
upper bounds to 153 and 159. There is no row of length five at this
weight. The lower rank comes from the length-three basis, products
within both cutoffs and convergent all-odd multizetas using the
proved associator comparison. In length four the all-odd cuts alone
have rank 17. Products bring the rank on these 20 columns to 18.

.. sage::

   from mev import Z, corner_constraints
   from mev.zetas import phi_dict
   keys, A = corner_constraints(22, 4)
   rows = [phi_dict(x) for x in Z(22, 5).basis()]
   T = matrix(QQ, [[v.get((("F", q),), 0) for q in keys] for v in rows])
   T.rank(), (T * A.transpose()).is_zero()
   [Z(22, r).known_subspace().dimension() for r in (4, 5)]

The dimension routine checks that the constructive rank equals the
upper count. The same check at weight 24 requires one more argument.

The missing four-letter direction at weight 24
-------------------------------------------------

.. sage::

   from mev import Z, QZ, xi
   Z(24, 6).filtration("length")
   [QZ(24, j).graded_dimensions() for j in (4, 5, 6)]
   Z(24, 6).hilbert_polynomial()
   a = xi(3, 3, 3, 5, 2, 2) - xi(3)**6/180
   Z(24, 4).reduction(a).verify()

Write :math:`F_{n,j}` for the span of the ordered words in :math:`j`
odd letters of sum :math:`n` in the normalized :math:`f`-alphabet.
Here the issue concerns :math:`F_{18,4}`, which has 20 columns. The
projections of :math:`Z_{22,4}` and :math:`\xi(3) Z_{20,3}` span
19 of them. Let :math:`B` be the row of
``corner_constraints(18,3)`` written as a three-letter tensor.
The remaining functional is proportional to

.. math::

   \lambda=[f_3,B].

It kills shuffle products. Successive odd cuts show that it vanishes
on the 560 convergent indices of weight 18 and depth four and the
1820 indices of depth five. Smaller depths vanish by the depth bound.
On :math:`\xi(3,3,3,5,2,2)` the functional is nonzero. The only
six-letter word of this weight is :math:`f_3^6`, here denoting
concatenation. Its coefficient is 4. Since the corresponding
coefficient of :math:`\xi(3)^6` is :math:`6!`, the element

.. math::

   a=\xi(3,3,3,5,2,2)-\frac{1}{180}\xi(3)^6

has coradical degree four. Its displayed multizeta expression has
depth six. We explain why its Eisenstein length is at most four.

Use the proved associator comparison
:math:`\mathcal U\log B_0=\log B_\infty` in bidegree
:math:`(19,6)` and take real parts. On the left, a shift
:math:`(A,B')` has length :math:`\ell\leq B'` and weight
:math:`A+B'`, with :math:`A\leq18`. Consider shifts of weight
strictly below 24. The coefficient of :math:`\log B_0` uses
multizetas of total weight at most :math:`6-B'`.

* For :math:`\ell=4` this coefficient is rational. For
  :math:`\ell=3` the only additional possibility is :math:`\xi(3)`
  at :math:`B'=3`, and the shift then has weight at most 20.
* For :math:`\ell\leq2` the multizetas involved have weight at
  most six. Those of weight at most four use only a constant and
  :math:`\xi(3)`. Weight five can occur only for :math:`B'\leq1`
  and uses also :math:`\xi(5)`. Weight six occurs only in the
  unshifted term. All these products belong to
  :math:`\mathcal M_{24,4}`.
* For :math:`\ell\geq5` the case :math:`B'=6` leaves a pure
  power of :math:`a` of degree greater than one in a Lie series
  and vanishes. For :math:`B'=5` the coefficient is rational and
  the shift has odd total Mellin exponent, so its real part vanishes.

At weight 24 the terms of length at least five have 76 columns.
There are 75 of length five and one of length six. Up to nonzero
column factors their entries are the integers ``Rtop(w,seq)`` in
``mev/_kernels/equations.py``.

On the right all multizetas have weight at most 18 and only even
weights contribute. The two-letter terms and the four-letter terms
of smaller weight already belong to :math:`Z_{22,4}`. In the
projection to :math:`\lambda` the product terms vanish, as do the
terms of depth at most five. Thus, up to a common nonzero scalar,
the extra column is obtained from

.. math::

   [a,K_{18,6}(a,ba-ab)],\qquad K=\log\Phi .

The letter :math:`a` in this bracket is the first formal letter of
the associator. Each second residue consumes a :math:`b`, so the
other residues have to contribute only their leading :math:`a`.
The calculation parses each occurrence of :math:`ba` or :math:`ab`
with signs :math:`+1` and :math:`-1` respectively and applies
the four odd cuts to the resulting binary word.

The augmented matrix has rank 77 on the 77 words specified in
``tools/verify_z24.py``. Solving on the left kills all 76 higher
columns and leaves a nonzero :math:`\lambda` component. The resulting
combination belongs to :math:`\mathcal M_{24,4}`. Its six-letter
coordinate must vanish by the coradical bound. Subtracting the lower
components and the other 19 directions gives the required inclusion
of :math:`F_{18,4}`, hence of the displayed element.

Completing the basis
--------------------

The convergent all-odd lifts in weights 20 and 19 contribute six
and three new directions respectively. The ranks on four letters of
sum 20 increase from 27 to 33 after adjoining the six generators
to all shuffles. On five letters of sum 19 the ranks increase from
12 to 15. The proved depth bound puts these lifts in the required
rectangles. Their proper cuts fix all coordinates except the pure
Tate constant or the single odd letter. For these independent
generators the section chooses that remaining coefficient to be zero.
This is a choice of :math:`f`-alphabet coordinates. Numerical evaluation
always uses the actual convergent multizetas.

Together with products, the resulting ranks are 238, 259 and 260
in lengths at most four, five and six. They attain the upper counts
after the ordered tests. Run ``python tools/verify_z24.py`` in the
Sage environment to repeat the rational calculations, including the
inverse sections and the quotient basis matrices.
